// SPDX-FileCopyrightText: 2025 Erin Catto
// SPDX-License-Identifier: MIT

#include "body.h"
#include "core.h"
#include "joint.h"
#include "math_internal.h"
#include "physics_world.h"
#include "solver.h"
#include "solver_set.h"
#include "recording.h"

// needed for dll export
#include "box3d/box3d.h"

// Elliptical cones
//
// The cone limits the swing of frame B's z-axis away from frame A's z-axis. Its tilt t is a vector in frame A's
// xy-plane: the swing angle along the direction the axis leans. A round cone is |t| <= coneAngle, solved as upstream
// does along the swing axis. An elliptical cone is (tx / coneAngle)^2 + (ty / coneAngleY)^2 <= 1, solved as one row
// along the ellipse's normal where the tilt points. The normal of a narrow ellipse swings across it just outside its
// tips, so one with the smaller angle under B3_BOX_CONE_RATIO of the larger is solved as a box, |tx| <= coneAngle and
// |ty| <= coneAngleY, with a row per axis that holds the side the tilt is on. A box side under B3_CONE_LOCK_ANGLE is
// held at zero both ways (a hinge). The box differs from the ellipse only near its corners.
//
// The rows are made again from the rotation at each warm start and solve (b3GetConeRows), so a row's direction and
// its distance from the limit always agree; only the impulses are kept (swingImpulse, swingImpulseY), and the solve
// leaves their sum in swingAxis for the joint's torque. An impulse is applied as -impulse * axis. A row's Jacobian is
// exact: for B's z-axis z = (X, Y, Z) in frame A, rho = |(X, Y)|, d = (X, Y) / rho and the swing angle theta, the tilt
// t = theta * d moves by dt = (Z * dot(d, dz) - rho * dZ) * d + (theta / rho) * dot(perp(d), dz) * perp(d). With
// dz = cross(w, z), the rate of dot(n, t) is dot(cross(z, g), w) for the g that gathers those terms.

#define B3_BOX_CONE_RATIO 0.25f
#define B3_CONE_LOCK_ANGLE 0.01f

typedef enum b3SphericalConeShape
{
	b3_roundCone,
	b3_ellipticalCone,
	b3_boxCone,
} b3SphericalConeShape;

static b3SphericalConeShape b3GetConeShape( const b3SphericalJoint* joint )
{
	float lower = b3MinFloat( joint->coneAngle, joint->coneAngleY );
	float upper = b3MaxFloat( joint->coneAngle, joint->coneAngleY );
	if ( lower == upper )
	{
		return b3_roundCone;
	}

	return lower < B3_BOX_CONE_RATIO * upper ? b3_boxCone : b3_ellipticalCone;
}

// A change of the cone's shape changes what its impulses mean: they start again
static void b3SetConeAngles( b3SphericalJoint* joint, float angleX, float angleY )
{
	b3SphericalConeShape before = b3GetConeShape( joint );
	joint->coneAngle = angleX;
	joint->coneAngleY = angleY;
	if ( b3GetConeShape( joint ) != before )
	{
		joint->swingImpulse = 0.0f;
		joint->swingImpulseY = 0.0f;
		joint->swingAxis = b3Vec3_zero;
	}
}

typedef struct b3ConeTilt
{
	// Frame B's z-axis in frame A
	b3Vec3 axis;

	// Swing angle and the length of the axis in frame A's xy-plane
	float angle;
	float rho;

	// The tilt: the swing angle along the direction the axis leans
	float x, y;
} b3ConeTilt;

// relQ is frame B relative to frame A
static b3ConeTilt b3GetConeTilt( b3Quat relQ )
{
	b3ConeTilt tilt;
	tilt.axis = b3RotateVector( relQ, b3Vec3_axisZ );
	tilt.rho = sqrtf( tilt.axis.x * tilt.axis.x + tilt.axis.y * tilt.axis.y );
	tilt.angle = b3Atan2( tilt.rho, tilt.axis.z );
	float scale = tilt.rho > FLT_EPSILON ? tilt.angle / tilt.rho : 1.0f;
	tilt.x = scale * tilt.axis.x;
	tilt.y = scale * tilt.axis.y;
	return tilt;
}

// The cone's swing limit in the direction (dx, dy), a unit vector in frame A's xy-plane
static float b3GetConeRadius( const b3SphericalJoint* joint, b3SphericalConeShape shape, float dx, float dy )
{
	float angleX = joint->coneAngle;
	float angleY = joint->coneAngleY;
	if ( shape == b3_roundCone )
	{
		return angleX;
	}

	if ( shape == b3_ellipticalCone )
	{
		float u = dx * angleY;
		float v = dy * angleX;
		float length = sqrtf( u * u + v * v );
		return length > FLT_EPSILON ? angleX * angleY / length : angleX;
	}

	float radius = FLT_MAX;
	if ( b3AbsFloat( dx ) > FLT_EPSILON )
	{
		radius = b3MinFloat( radius, angleX / b3AbsFloat( dx ) );
	}
	if ( b3AbsFloat( dy ) > FLT_EPSILON )
	{
		radius = b3MinFloat( radius, angleY / b3AbsFloat( dy ) );
	}
	return radius;
}

// The Jacobian, in frame A, of the tilt along n (a unit vector in frame A's xy-plane)
static b3Vec3 b3GetConeRowJacobian( b3ConeTilt tilt, b3Vec3 n )
{
	if ( tilt.rho < 1.0e-4f )
	{
		// B's z-axis on frame A's: a turn about the in-plane axis perpendicular to n. Turned over (a swing near pi)
		// the tilt has no direction to measure: no row.
		return tilt.axis.z > 0.0f ? ( b3Vec3 ){ -n.y, n.x, 0.0f } : b3Vec3_zero;
	}

	float dx = tilt.axis.x / tilt.rho;
	float dy = tilt.axis.y / tilt.rho;
	float radial = n.x * dx + n.y * dy;
	float tangential = n.y * dx - n.x * dy;
	float scale = tilt.angle / tilt.rho;

	b3Vec3 g;
	g.x = radial * tilt.axis.z * dx - tangential * scale * dy;
	g.y = radial * tilt.axis.z * dy + tangential * scale * dx;
	g.z = -radial * tilt.rho;
	return b3Cross( tilt.axis, g );
}

// The swing rows of an elliptical or box cone for the frames' rotations now
typedef struct b3ConeRows
{
	// World axes: an impulse p is applied as -p * axis
	b3Vec3 axisX, axisY;

	// How far each row is from its limit, positive inside
	float separationX, separationY;

	// The side each row holds: 1 its positive side (impulse at least zero), -1 its negative side (at most zero),
	// 0 both (a locked box side, held at zero)
	float sideX, sideY;

	int count;
} b3ConeRows;

static void b3SetBoxRow( float tilt, float limit, float* separation, float* side )
{
	if ( limit < B3_CONE_LOCK_ANGLE )
	{
		*side = 0.0f;
		*separation = -tilt;
	}
	else if ( tilt >= 0.0f )
	{
		*side = 1.0f;
		*separation = limit - tilt;
	}
	else
	{
		*side = -1.0f;
		*separation = limit + tilt;
	}
}

static b3ConeRows b3GetConeRows( const b3SphericalJoint* joint, b3SphericalConeShape shape, b3Quat quatA, b3Quat quatB )
{
	b3ConeRows rows = { 0 };
	b3ConeTilt tilt = b3GetConeTilt( b3InvMulQuat( quatA, quatB ) );
	float angleX = joint->coneAngle;
	float angleY = joint->coneAngleY;

	if ( shape == b3_ellipticalCone )
	{
		// The ellipse's normal where the tilt points, and the distance to the ellipse to first order:
		// ( 1 - rho ) / |grad rho| for rho, the tilt measured in the cone's angles
		float gx = tilt.x / ( angleX * angleX );
		float gy = tilt.y / ( angleY * angleY );
		float length = sqrtf( gx * gx + gy * gy );
		b3Vec3 normal = b3Vec3_axisX;
		rows.separationX = b3MinFloat( angleX, angleY );
		if ( length > FLT_EPSILON )
		{
			normal = ( b3Vec3 ){ gx / length, gy / length, 0.0f };
			float ex = tilt.x / angleX;
			float ey = tilt.y / angleY;
			float rho = sqrtf( ex * ex + ey * ey );
			rows.separationX = ( 1.0f - rho ) * rho / length;
		}

		rows.axisX = b3RotateVector( quatA, b3GetConeRowJacobian( tilt, normal ) );
		rows.sideX = 1.0f;
		rows.count = 1;
		return rows;
	}

	rows.axisX = b3RotateVector( quatA, b3GetConeRowJacobian( tilt, b3Vec3_axisX ) );
	rows.axisY = b3RotateVector( quatA, b3GetConeRowJacobian( tilt, b3Vec3_axisY ) );
	b3SetBoxRow( tilt.x, angleX, &rows.separationX, &rows.sideX );
	b3SetBoxRow( tilt.y, angleY, &rows.separationY, &rows.sideY );
	rows.count = 2;
	return rows;
}

float b3GetSphericalConeViolation( const b3SphericalJoint* joint, b3Quat relQ )
{
	b3SphericalConeShape shape = b3GetConeShape( joint );
	if ( shape == b3_roundCone )
	{
		float swingAngle = b3GetSwingAngle( relQ );
		return b3MaxFloat( 0.0f, swingAngle - joint->coneAngle );
	}

	b3ConeTilt tilt = b3GetConeTilt( relQ );
	if ( tilt.angle < FLT_EPSILON )
	{
		return 0.0f;
	}

	float radius = b3GetConeRadius( joint, shape, tilt.x / tilt.angle, tilt.y / tilt.angle );
	return b3MaxFloat( 0.0f, tilt.angle - radius );
}

// A cone row: C = separation, with dC/dt = -dot( axis, cdot ). A row with a side holds C >= 0 on that side (its
// impulse has the side's sign); a row without one holds C = 0.
static void b3SolveConeRow( b3JointSim* base, b3StepContext* context, bool useBias, float separation, b3Vec3 axis,
							float side, float* impulse, b3Matrix3 invInertiaSum, b3Vec3* cdot, b3Vec3* angularImpulse )
{
	b3Vec3 response = b3MulMV( invInertiaSum, axis );
	float k = b3Dot( axis, response );
	if ( k <= 0.0f )
	{
		return;
	}

	float mass = 1.0f / k;
	float bias = 0.0f;
	float massScale = 1.0f;
	float impulseScale = 0.0f;
	if ( side != 0.0f && separation > 0.0f )
	{
		// speculation
		bias = separation * context->inv_h;
	}
	else if ( useBias )
	{
		bias = base->constraintSoftness.biasRate * separation;
		massScale = base->constraintSoftness.massScale;
		impulseScale = base->constraintSoftness.impulseScale;
	}

	// In the row's own sign, where the impulse that holds its side is positive
	float sign = side < 0.0f ? -1.0f : 1.0f;
	float rowCdot = -sign * b3Dot( *cdot, axis );
	float oldImpulse = sign * *impulse;
	float deltaImpulse = -massScale * mass * ( rowCdot + bias ) - impulseScale * oldImpulse;
	if ( side != 0.0f )
	{
		deltaImpulse = b3MaxFloat( deltaImpulse, -oldImpulse );
	}
	*impulse = sign * ( oldImpulse + deltaImpulse );

	float applied = sign * deltaImpulse;
	*cdot = b3MulSub( *cdot, applied, response );
	*angularImpulse = b3MulSub( *angularImpulse, applied, axis );
}

void b3SphericalJoint_EnableConeLimit( b3JointId jointId, bool enableLimit )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableConeLimit, jointId, enableLimit );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	if ( enableLimit != base->sphericalJoint.enableConeLimit )
	{
		base->sphericalJoint.swingImpulse = 0.0f;
		base->sphericalJoint.swingImpulseY = 0.0f;
		if ( b3GetConeShape( &base->sphericalJoint ) != b3_roundCone )
		{
			base->sphericalJoint.swingAxis = b3Vec3_zero;
		}
	}
	base->sphericalJoint.enableConeLimit = enableLimit;
}

bool b3SphericalJoint_IsConeLimitEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableConeLimit;
}

float b3SphericalJoint_GetConeLimit( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.coneAngle;
}

void b3SphericalJoint_SetConeLimit( b3JointId jointId, float angleRadians )
{
	B3_CHECK_INPUT( b3IsValidFloat( angleRadians ) && 0 <= angleRadians && angleRadians <= 0.5f * B3_PI );

	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetConeLimit, jointId, angleRadians );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	b3SetConeAngles( &base->sphericalJoint, angleRadians, angleRadians );
}

void b3SphericalJoint_SetConeLimits( b3JointId jointId, float angleX, float angleY )
{
	B3_CHECK_INPUT( b3IsValidFloat( angleX ) && 0 <= angleX && angleX <= 0.5f * B3_PI );
	B3_CHECK_INPUT( b3IsValidFloat( angleY ) && 0 <= angleY && angleY <= 0.5f * B3_PI );

	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetConeLimits, jointId, angleX, angleY );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	b3SetConeAngles( &base->sphericalJoint, angleX, angleY );
}

float b3SphericalJoint_GetConeLimitY( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.coneAngleY;
}

float b3SphericalJoint_GetConeAngle( b3JointId jointId )
{
	b3World* world = b3GetWorld( jointId.world0 );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	b3WorldTransform transformA = b3GetBodyTransform( world, base->bodyIdA );
	b3WorldTransform transformB = b3GetBodyTransform( world, base->bodyIdB );

	b3Quat quatA = b3MulQuat( transformA.q, base->localFrameA.q );
	b3Quat quatB = b3MulQuat( transformB.q, base->localFrameB.q );

	if ( b3DotQuat( quatA, quatB ) < 0.0f )
	{
		// this keeps the swing angle in the range [0, pi]
		quatB = b3NegateQuat( quatB );
	}

	b3Quat relQ = b3InvMulQuat( quatA, quatB );

	return b3GetSwingAngle( relQ );
}

void b3SphericalJoint_EnableTwistLimit( b3JointId jointId, bool enableLimit )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableTwistLimit, jointId, enableLimit );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	if ( enableLimit != base->sphericalJoint.enableTwistLimit )
	{
		base->sphericalJoint.lowerTwistImpulse = 0.0f;
		base->sphericalJoint.upperTwistImpulse = 0.0f;
	}
	base->sphericalJoint.enableTwistLimit = enableLimit;
}

bool b3SphericalJoint_IsTwistLimitEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableTwistLimit;
}

float b3SphericalJoint_GetLowerTwistLimit( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.lowerTwistAngle;
}

float b3SphericalJoint_GetUpperTwistLimit( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.upperTwistAngle;
}

void b3SphericalJoint_SetTwistLimits( b3JointId jointId, float lowerLimitRadians, float upperLimitRadians )
{
	B3_CHECK_INPUT( b3IsValidFloat( lowerLimitRadians ) );
	B3_CHECK_INPUT( b3IsValidFloat( upperLimitRadians ) );

	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetTwistLimits, jointId, lowerLimitRadians, upperLimitRadians );

	float lowerAngle = b3MinFloat( lowerLimitRadians, upperLimitRadians );
	float upperAngle = b3MaxFloat( lowerLimitRadians, upperLimitRadians );

	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.lowerTwistAngle = b3ClampFloat( lowerAngle, -0.99f * B3_PI, 0.99f * B3_PI );
	base->sphericalJoint.upperTwistAngle = b3ClampFloat( upperAngle, -0.99f * B3_PI, 0.99f * B3_PI );
}

float b3SphericalJoint_GetTwistAngle( b3JointId jointId )
{
	b3World* world = b3GetWorld( jointId.world0 );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	b3WorldTransform transformA = b3GetBodyTransform( world, base->bodyIdA );
	b3WorldTransform transformB = b3GetBodyTransform( world, base->bodyIdB );

	b3Quat quatA = b3MulQuat( transformA.q, base->localFrameA.q );
	b3Quat quatB = b3MulQuat( transformB.q, base->localFrameB.q );

	if ( b3DotQuat( quatA, quatB ) < 0.0f )
	{
		// this keeps the twist angle in the range [-pi, pi]
		quatB = b3NegateQuat( quatB );
	}

	b3Quat relQ = b3InvMulQuat( quatA, quatB );

	return b3GetTwistAngle( relQ );
}

void b3SphericalJoint_EnableSpring( b3JointId jointId, bool enableSpring )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableSpring, jointId, enableSpring );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	if ( enableSpring != base->sphericalJoint.enableSpring )
	{
		base->sphericalJoint.springImpulse = b3Vec3_zero;
	}
	base->sphericalJoint.enableSpring = enableSpring;
}

bool b3SphericalJoint_IsSpringEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableSpring;
}

void b3SphericalJoint_SetTargetRotation( b3JointId jointId, b3Quat targetRotation )
{
	B3_CHECK_INPUT( b3IsValidQuat( targetRotation ) );

	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetTargetRotation, jointId, targetRotation );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.targetRotation = targetRotation;
}

b3Quat b3SphericalJoint_GetTargetRotation( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.targetRotation;
}

void b3SphericalJoint_SetSpringHertz( b3JointId jointId, float hertz )
{
	B3_CHECK_INPUT( b3IsValidFloat( hertz ) && hertz >= 0.0f );

	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetSpringHertz, jointId, hertz );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.hertz = hertz;
}

float b3SphericalJoint_GetSpringHertz( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.hertz;
}

void b3SphericalJoint_SetSpringDampingRatio( b3JointId jointId, float dampingRatio )
{
	B3_CHECK_INPUT( b3IsValidFloat( dampingRatio ) && dampingRatio >= 0.0f );

	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetSpringDampingRatio, jointId, dampingRatio );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.dampingRatio = dampingRatio;
}

float b3SphericalJoint_GetSpringDampingRatio( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.dampingRatio;
}

void b3SphericalJoint_EnableMotor( b3JointId jointId, bool enableMotor )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableMotor, jointId, enableMotor );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	if ( enableMotor != base->sphericalJoint.enableMotor )
	{
		base->sphericalJoint.motorImpulse = b3Vec3_zero;
	}
	base->sphericalJoint.enableMotor = enableMotor;
}

bool b3SphericalJoint_IsMotorEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableMotor;
}

void b3SphericalJoint_SetMotorVelocity( b3JointId jointId, b3Vec3 motorVelocity )
{
	B3_CHECK_INPUT( b3IsValidVec3( motorVelocity ) );

	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetMotorVelocity, jointId, motorVelocity );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.motorVelocity = motorVelocity;
}

b3Vec3 b3SphericalJoint_GetMotorVelocity( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.motorVelocity;
}

void b3SphericalJoint_SetMaxMotorTorque( b3JointId jointId, float maxForce )
{
	B3_CHECK_INPUT( b3IsValidFloat( maxForce ) && maxForce >= 0.0f );

	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetMaxMotorTorque, jointId, maxForce );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.maxMotorTorque = maxForce;
}

float b3SphericalJoint_GetMaxMotorTorque( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.maxMotorTorque;
}

b3Vec3 b3SphericalJoint_GetMotorTorque( b3JointId jointId )
{
	b3World* world = b3GetWorld( jointId.world0 );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return b3MulSV( world->inv_h, base->sphericalJoint.motorImpulse );
}

b3Vec3 b3GetSphericalJointForce( b3World* world, b3JointSim* base )
{
	b3Vec3 force = b3MulSV( world->inv_h, base->sphericalJoint.linearImpulse );
	return force;
}

b3Vec3 b3GetSphericalJointTorque( b3World* world, b3JointSim* base )
{
	b3SphericalJoint* joint = &base->sphericalJoint;
	b3Vec3 impulse = b3Add( joint->springImpulse, joint->motorImpulse );
	if ( joint->enableConeLimit && b3GetConeShape( joint ) != b3_roundCone )
	{
		// The solve leaves the swing rows' summed impulse here
		impulse = b3Sub( impulse, joint->swingAxis );
	}
	else
	{
		impulse = b3MulSub( impulse, joint->swingImpulse, joint->swingAxis );
	}
	impulse = b3MulAdd( impulse, joint->lowerTwistImpulse - joint->upperTwistImpulse, joint->twistJacobian );
	return b3MulSV( world->inv_h, impulse );
}

// Point-to-point constraint
// C = p2 - p1
// Cdot = v2 - v1
//      = v2 + cross(w2, r2) - v1 - cross(w1, r1)
// J = [-I r1_skew I -r2_skew ]
// K = J * invM * transpose(J)
// transpose(skew(r)) = -skew(r)
// K = diag(1/m1 + 1/m2) - r1_skew * invI1 * r1_skew - r2_skew * invI2 * r2_skew

// r_skew = R * skew(r_local) * RT
// invI = R * invI_local * RT
// r_skew * invI * r_skew = R * skew(r_local) * RT * R * invI_local * RT * R * r_skew * RT
//                        = R * ( skew(r_local) * invI_local * skew(r_local) ) * RT

void b3PrepareSphericalJoint( b3JointSim* base, b3StepContext* context )
{
	B3_ASSERT( base->type == b3_sphericalJoint );

	b3World* world = context->world;

	b3Body* bodyA = b3Array_Get( world->bodies, base->bodyIdA  );
	b3Body* bodyB = b3Array_Get( world->bodies, base->bodyIdB  );

	B3_ASSERT( bodyA->setIndex == b3_awakeSet || bodyB->setIndex == b3_awakeSet );
	b3SolverSet* setA = b3GetFixedSolverSet( world, bodyA->setIndex );
	b3SolverSet* setB = b3GetFixedSolverSet( world, bodyB->setIndex );

	int localIndexA = bodyA->localIndex;
	int localIndexB = bodyB->localIndex;

	b3BodySim* bodySimA = b3Array_Get( setA->bodySims, localIndexA  );
	b3BodySim* bodySimB = b3Array_Get( setB->bodySims, localIndexB  );

	base->invMassA = bodySimA->invMass;
	base->invMassB = bodySimB->invMass;
	base->invIA = bodySimA->invInertiaWorld;
	base->invIB = bodySimB->invInertiaWorld;

	b3Matrix3 invInertiaSum = b3AddMM( base->invIA, base->invIB );
	base->fixedRotation = b3Det( invInertiaSum ) < 1000.0f * FLT_MIN;

	b3SphericalJoint* joint = &base->sphericalJoint;
	joint->indexA = bodyA->setIndex == b3_awakeSet ? localIndexA : B3_NULL_INDEX;
	joint->indexB = bodyB->setIndex == b3_awakeSet ? localIndexB : B3_NULL_INDEX;

	// Compute joint anchor frames with world space rotation, relative to center of mass
	joint->frameA.q = b3MulQuat( bodySimA->transform.q, base->localFrameA.q );
	joint->frameA.p = b3RotateVector( bodySimA->transform.q, b3Sub( base->localFrameA.p, bodySimA->localCenter ) );
	joint->frameB.q = b3MulQuat( bodySimB->transform.q, base->localFrameB.q );
	joint->frameB.p = b3RotateVector( bodySimB->transform.q, b3Sub( base->localFrameB.p, bodySimB->localCenter ) );

	joint->deltaCenter = b3SubPos( bodySimB->center, bodySimA->center );

	// Cone axis is the z-axis of body A.
	b3Vec3 coneAxis = b3RotateVector( joint->frameA.q, b3Vec3_axisZ );

	// Twist axis is the z-axis of body B.
	b3Vec3 twistAxis = b3RotateVector( joint->frameB.q, b3Vec3_axisZ );

	if ( joint->enableConeLimit )
	{
		if ( b3GetConeShape( joint ) == b3_roundCone )
		{
			// Swing axis may be zero
			b3Vec3 swingAxis = b3Normalize( b3Cross( coneAxis, twistAxis ) );
			float k = b3Dot( swingAxis, b3MulMV( invInertiaSum, swingAxis ) );
			joint->swingMass = k > 0.0f ? 1.0f / k : 0.0f;
			joint->swingAxis = swingAxis;
		}
	}

	if ( joint->enableTwistLimit )
	{
		b3Quat relQ = b3InvMulQuat( joint->frameA.q, joint->frameB.q );
		float tanThetaOver2 = sqrtf( ( relQ.v.x * relQ.v.x + relQ.v.y * relQ.v.y ) / ( relQ.v.z * relQ.v.z + relQ.s * relQ.s ) );

		// todo verify this Jacobian using a finite difference, unit test?
		b3Vec3 swingAxis = b3Normalize( b3Cross( coneAxis, twistAxis ) );
		b3Vec3 perpAxis = b3Cross( swingAxis, coneAxis );
		b3Vec3 twistJacobian = b3MulAdd( coneAxis, tanThetaOver2, perpAxis );
		float k = b3Dot( twistJacobian, b3MulMV( invInertiaSum, twistJacobian ) );
		joint->twistMass = k > 0.0f ? 1.0f / k : 0.0f;
		joint->twistJacobian = twistJacobian;
	}

	if ( base->fixedRotation == false )
	{
		joint->rotationMass = b3InvertMatrix( invInertiaSum );
	}
	else
	{
		joint->rotationMass = b3Mat3_zero;
	}

	joint->springSoftness = b3MakeSoft( joint->hertz, joint->dampingRatio, context->h );

	if ( context->enableWarmStarting == false )
	{
		joint->linearImpulse = b3Vec3_zero;
		joint->motorImpulse = b3Vec3_zero;
		joint->springImpulse = b3Vec3_zero;
		joint->swingImpulse = 0.0f;
		joint->swingImpulseY = 0.0f;
		joint->lowerTwistImpulse = 0.0f;
		joint->upperTwistImpulse = 0.0f;
	}
	else if ( base->fixedRotation )
	{
		joint->motorImpulse = b3Vec3_zero;
		joint->springImpulse = b3Vec3_zero;
		joint->swingImpulse = 0.0f;
		joint->swingImpulseY = 0.0f;
		joint->lowerTwistImpulse = 0.0f;
		joint->upperTwistImpulse = 0.0f;
	}

	// An elliptical or box cone's swingAxis is its impulses' sum (for the torque): it goes when they do, as a joint
	// whose bodies cannot turn is not solved to write it again
	if ( b3GetConeShape( joint ) != b3_roundCone && joint->swingImpulse == 0.0f && joint->swingImpulseY == 0.0f )
	{
		joint->swingAxis = b3Vec3_zero;
	}
}

void b3WarmStartSphericalJoint( b3JointSim* base, b3StepContext* context )
{
	B3_ASSERT( base->type == b3_sphericalJoint );

	float mA = base->invMassA;
	float mB = base->invMassB;
	b3Matrix3 iA = base->invIA;
	b3Matrix3 iB = base->invIB;

	// dummy state for static bodies
	b3BodyState dummyState = b3_identityBodyState;

	b3SphericalJoint* joint = &base->sphericalJoint;

	b3BodyState* stateA = joint->indexA == B3_NULL_INDEX ? &dummyState : context->states + joint->indexA;
	b3BodyState* stateB = joint->indexB == B3_NULL_INDEX ? &dummyState : context->states + joint->indexB;

	b3Vec3 vA = stateA->linearVelocity;
	b3Vec3 wA = stateA->angularVelocity;
	b3Vec3 vB = stateB->linearVelocity;
	b3Vec3 wB = stateB->angularVelocity;

	b3Vec3 rA = b3RotateVector( stateA->deltaRotation, joint->frameA.p );
	b3Vec3 rB = b3RotateVector( stateB->deltaRotation, joint->frameB.p );

	b3Vec3 angularImpulse = b3Add( joint->springImpulse, joint->motorImpulse );
	b3SphericalConeShape coneShape = b3GetConeShape( joint );
	if ( joint->enableConeLimit && coneShape != b3_roundCone )
	{
		if ( joint->swingImpulse != 0.0f || joint->swingImpulseY != 0.0f )
		{
			b3Quat quatA = b3MulQuat( stateA->deltaRotation, joint->frameA.q );
			b3Quat quatB = b3MulQuat( stateB->deltaRotation, joint->frameB.q );
			b3ConeRows rows = b3GetConeRows( joint, coneShape, quatA, quatB );
			angularImpulse = b3MulSub( angularImpulse, joint->swingImpulse, rows.axisX );
			angularImpulse = b3MulSub( angularImpulse, joint->swingImpulseY, rows.axisY );
		}
	}
	else
	{
		angularImpulse = b3MulSub( angularImpulse, joint->swingImpulse, joint->swingAxis );
	}
	angularImpulse = b3MulAdd( angularImpulse, joint->lowerTwistImpulse - joint->upperTwistImpulse, joint->twistJacobian );

	vA = b3MulSub( vA, mA, joint->linearImpulse );
	wA = b3Sub( wA, b3MulMV( iA, b3Add( b3Cross( rA, joint->linearImpulse ), angularImpulse ) ) );

	vB = b3MulAdd( vB, mB, joint->linearImpulse );
	wB = b3Add( wB, b3MulMV( iB, b3Add( b3Cross( rB, joint->linearImpulse ), angularImpulse ) ) );

	if ( stateA->flags & b3_dynamicFlag )
	{
		stateA->linearVelocity = vA;
		stateA->angularVelocity = wA;
	}

	if ( stateB->flags & b3_dynamicFlag )
	{
		stateB->linearVelocity = vB;
		stateB->angularVelocity = wB;
	}
}

void b3SolveSphericalJoint( b3JointSim* base, b3StepContext* context, bool useBias )
{
	float mA = base->invMassA;
	float mB = base->invMassB;
	b3Matrix3 iA = base->invIA;
	b3Matrix3 iB = base->invIB;

	// dummy state for static bodies
	b3BodyState dummyState = b3_identityBodyState;

	b3SphericalJoint* joint = &base->sphericalJoint;
	b3BodyState* stateA = joint->indexA == B3_NULL_INDEX ? &dummyState : context->states + joint->indexA;
	b3BodyState* stateB = joint->indexB == B3_NULL_INDEX ? &dummyState : context->states + joint->indexB;

	b3Vec3 vA = stateA->linearVelocity;
	b3Vec3 wA = stateA->angularVelocity;
	b3Vec3 vB = stateB->linearVelocity;
	b3Vec3 wB = stateB->angularVelocity;

	bool fixedRotation = base->fixedRotation;
	b3Quat quatA = b3MulQuat( stateA->deltaRotation, joint->frameA.q );
	b3Quat quatB = b3MulQuat( stateB->deltaRotation, joint->frameB.q );

	b3Quat relQ = b3InvMulQuat( quatA, quatB );

	if ( fixedRotation == false &&
		 ( joint->enableSpring || joint->enableMotor || joint->enableTwistLimit || joint->enableConeLimit ) )
	{
		b3Matrix3 invInertiaSum = b3AddMM( iA, iB );
		b3Vec3 cdot = b3Sub( wB, wA );
		b3Vec3 angularImpulse = b3Vec3_zero;

		// Solve spring
		if ( joint->enableSpring )
		{
			// Rotation constraint error
			b3Vec3 deltaRotation = b3DeltaQuatToRotation( relQ, joint->targetRotation );
			b3Vec3 c = b3Neg( b3RotateVector( quatA, deltaRotation ) );

			b3Vec3 bias = b3MulSV( joint->springSoftness.biasRate, c );
			float massScale = joint->springSoftness.massScale;
			float impulseScale = joint->springSoftness.impulseScale;

			b3Vec3 impulse = b3MulSub( b3MulSV( -massScale, b3MulMV( joint->rotationMass, b3Add( cdot, bias ) ) ),
									   impulseScale, joint->springImpulse );
			joint->springImpulse = b3Add( joint->springImpulse, impulse );

			cdot = b3Add( cdot, b3MulMV( invInertiaSum, impulse ) );
			angularImpulse = b3Add( angularImpulse, impulse );
		}

		if ( joint->enableMotor )
		{
			// Motor velocity in joint frame A.
			b3Vec3 motorVelocity = b3RotateVector( quatA, joint->motorVelocity );
			b3Vec3 lambda = b3Neg( b3MulMV( joint->rotationMass, b3Sub( cdot, motorVelocity ) ) );
			b3Vec3 newImpulse = b3Add( joint->motorImpulse, lambda );
			float length = b3Length( newImpulse );
			float maxImpulse = joint->maxMotorTorque * context->h;
			if ( length > maxImpulse )
			{
				newImpulse = b3MulSV( maxImpulse / length, newImpulse );
			}

			lambda = b3Sub( newImpulse, joint->motorImpulse );
			joint->motorImpulse = newImpulse;

			cdot = b3Add( cdot, b3MulMV( invInertiaSum, lambda ) );
			angularImpulse = b3Add( angularImpulse, lambda );
		}

		if ( joint->enableTwistLimit )
		{
			float twistAngle = b3GetTwistAngle( relQ );

			// todo does an updated twist axis help?

			b3Vec3 twistJacobian = joint->twistJacobian;
			b3Vec3 twistResponse = b3MulMV( invInertiaSum, twistJacobian );

			// Lower limit
			{
				float c = twistAngle - joint->lowerTwistAngle;
				float bias = 0.0f;
				float massScale = 1.0f;
				float impulseScale = 0.0f;
				if ( c > 0.0f )
				{
					// speculation
					bias = c * context->inv_h;
				}
				else if ( useBias )
				{
					bias = base->constraintSoftness.biasRate * c;
					massScale = base->constraintSoftness.massScale;
					impulseScale = base->constraintSoftness.impulseScale;
				}

				float twistCdot = b3Dot( cdot, twistJacobian );
				float oldImpulse = joint->lowerTwistImpulse;
				float deltaImpulse =
					b3MaxFloat( -massScale * joint->twistMass * ( twistCdot + bias ) - impulseScale * oldImpulse, -oldImpulse );
				joint->lowerTwistImpulse = oldImpulse + deltaImpulse;

				cdot = b3MulAdd( cdot, deltaImpulse, twistResponse );
				angularImpulse = b3MulAdd( angularImpulse, deltaImpulse, twistJacobian );
			}

			// Upper limit
			{
				float c = joint->upperTwistAngle - twistAngle;
				float bias = 0.0f;
				float massScale = 1.0f;
				float impulseScale = 0.0f;
				if ( c > 0.0f )
				{
					// speculation
					bias = c * context->inv_h;
				}
				else if ( useBias )
				{
					bias = base->constraintSoftness.biasRate * c;
					massScale = base->constraintSoftness.massScale;
					impulseScale = base->constraintSoftness.impulseScale;
				}

				// sign flipped on Cdot
				float twistCdot = -b3Dot( cdot, twistJacobian );
				float oldImpulse = joint->upperTwistImpulse;
				float deltaImpulse =
					b3MaxFloat( -massScale * joint->twistMass * ( twistCdot + bias ) - impulseScale * oldImpulse, -oldImpulse );
				joint->upperTwistImpulse = oldImpulse + deltaImpulse;

				// sign flipped on applied impulse
				cdot = b3MulSub( cdot, deltaImpulse, twistResponse );
				angularImpulse = b3MulSub( angularImpulse, deltaImpulse, twistJacobian );
			}
		}

		b3SphericalConeShape coneShape = b3GetConeShape( joint );
		if ( joint->enableConeLimit && coneShape != b3_roundCone )
		{
			b3ConeRows rows = b3GetConeRows( joint, coneShape, quatA, quatB );
			b3SolveConeRow( base, context, useBias, rows.separationX, rows.axisX, rows.sideX, &joint->swingImpulse,
							invInertiaSum, &cdot, &angularImpulse );
			if ( rows.count == 2 )
			{
				b3SolveConeRow( base, context, useBias, rows.separationY, rows.axisY, rows.sideY, &joint->swingImpulseY,
								invInertiaSum, &cdot, &angularImpulse );
			}

			// For the joint's torque
			joint->swingAxis = b3Add( b3MulSV( joint->swingImpulse, rows.axisX ), b3MulSV( joint->swingImpulseY, rows.axisY ) );
		}
		else if ( joint->enableConeLimit )
		{
			float swingAngle = b3GetSwingAngle( relQ );

			// todo does an updated swing axis help?
			// b3Vec3 axisA = b3RotateVector( quatA, b3Vec3_axisZ );
			// b3Vec3 axisB = b3RotateVector( quatB, b3Vec3_axisZ );
			// b3Vec3 swingAxis = b3Normalize( b3Cross( axisA, axisB ) );
			// joint->swingAxis = swingAxis;

			b3Vec3 swingAxis = joint->swingAxis;

			float c = joint->coneAngle - swingAngle;
			float bias = 0.0f;
			float massScale = 1.0f;
			float impulseScale = 0.0f;
			if ( c > 0.0f )
			{
				// speculation
				bias = c * context->inv_h;
			}
			else if ( useBias )
			{
				bias = base->constraintSoftness.biasRate * c;
				massScale = base->constraintSoftness.massScale;
				impulseScale = base->constraintSoftness.impulseScale;
			}

			// sign flipped on Cdot
			float swingCdot = -b3Dot( cdot, swingAxis );
			float oldImpulse = joint->swingImpulse;
			float deltaImpulse =
				b3MaxFloat( -massScale * joint->swingMass * ( swingCdot + bias ) - impulseScale * oldImpulse, -oldImpulse );
			joint->swingImpulse = oldImpulse + deltaImpulse;

			// sign flipped on applied impulse
			angularImpulse = b3MulSub( angularImpulse, deltaImpulse, swingAxis );
		}

		wA = b3Sub( wA, b3MulMV( iA, angularImpulse ) );
		wB = b3Add( wB, b3MulMV( iB, angularImpulse ) );
	}

	// Solve point-to-point constraint
	{
		b3Vec3 rA = b3RotateVector( stateA->deltaRotation, joint->frameA.p );
		b3Vec3 rB = b3RotateVector( stateB->deltaRotation, joint->frameB.p );

		b3Vec3 cdot = b3Sub( b3Sub( b3Add( vB, b3Cross( wB, rB ) ), vA ), b3Cross( wA, rA ) );

		b3Vec3 bias = b3Vec3_zero;
		float massScale = 1.0f;
		float impulseScale = 0.0f;
		if ( useBias )
		{
			b3Vec3 dcA = stateA->deltaPosition;
			b3Vec3 dcB = stateB->deltaPosition;

			b3Vec3 separation = b3Add( b3Sub( dcB, dcA ), b3Sub( rB, rA ) );
			separation = b3Add( separation, joint->deltaCenter );

			bias = b3MulSV( base->constraintSoftness.biasRate, separation );
			massScale = base->constraintSoftness.massScale;
			impulseScale = base->constraintSoftness.impulseScale;
		}

		b3Vec3 b = b3SolvePointConstraint( mA, mB, base->invIA, base->invIB, rA, rB, b3Add( cdot, bias ) );

		b3Vec3 impulse = b3MulSub( b3MulSV( -massScale, b ), impulseScale, joint->linearImpulse );
		joint->linearImpulse = b3Add( joint->linearImpulse, impulse );

		vA = b3MulSub( vA, mA, impulse );
		wA = b3Sub( wA, b3MulMV( iA, b3Cross( rA, impulse ) ) );
		vB = b3MulAdd( vB, mB, impulse );
		wB = b3Add( wB, b3MulMV( iB, b3Cross( rB, impulse ) ) );
	}

	if ( stateA->flags & b3_dynamicFlag )
	{
		stateA->linearVelocity = vA;
		stateA->angularVelocity = wA;
	}

	if ( stateB->flags & b3_dynamicFlag )
	{
		stateB->linearVelocity = vB;
		stateB->angularVelocity = wB;
	}
}

void b3DrawSphericalJoint( b3DebugDraw* draw, b3JointSim* base, b3WorldTransform transformA, b3WorldTransform transformB, float scale )
{
	b3WorldTransform frameA = b3MulWorldTransforms( transformA, base->localFrameA );

	float length1 = 0.1f * scale;
	draw->DrawSegmentFcn( frameA.p, b3OffsetPos( frameA.p, b3MulSV( length1, b3RotateVector( frameA.q, b3Vec3_axisX ) ) ), b3_colorRed,
						  draw->context );
	draw->DrawSegmentFcn( frameA.p, b3OffsetPos( frameA.p, b3MulSV( length1, b3RotateVector( frameA.q, b3Vec3_axisY ) ) ), b3_colorGreen,
						  draw->context );
	draw->DrawSegmentFcn( frameA.p, b3OffsetPos( frameA.p, b3MulSV( length1, b3RotateVector( frameA.q, b3Vec3_axisZ ) ) ), b3_colorBlue,
						  draw->context );

	b3WorldTransform frameB = b3MulWorldTransforms( transformB, base->localFrameB );

	float length2 = 0.2f * scale;
	draw->DrawSegmentFcn( frameB.p, b3OffsetPos( frameB.p, b3MulSV( length2, b3RotateVector( frameB.q, b3Vec3_axisZ ) ) ), b3_colorOrange,
						  draw->context );

	b3SphericalJoint* joint = &base->sphericalJoint;
	enum { kSliceCount = 16 };

	// Twist limit
	if ( joint->enableTwistLimit )
	{
		b3Quat quatA = frameA.q;
		b3Quat quatB = frameB.q;

		if ( b3DotQuat( quatA, quatB ) < 0.0f )
		{
			// this keeps the twist angle in the range [-pi, pi]
			quatB = b3NegateQuat( quatB );
		}

		b3Quat relQ = b3InvMulQuat( quatA, quatB );

		const float wedgeRadius = 0.1f * scale;
		for ( int index = 0; index < kSliceCount; ++index )
		{
			float t1 = (float)( index + 0 ) / kSliceCount;
			float alpha1 = ( 1.0f - t1 ) * joint->lowerTwistAngle + t1 * joint->upperTwistAngle;
			float t2 = (float)( index + 1 ) / kSliceCount;
			float alpha2 = ( 1.0f - t2 ) * joint->lowerTwistAngle + t2 * joint->upperTwistAngle;

			b3Vec3 vertex1 = { wedgeRadius * b3Cos( alpha1 ), wedgeRadius * b3Sin( alpha1 ), 0.0f };
			b3Vec3 vertex2 = { wedgeRadius * b3Cos( alpha2 ), wedgeRadius * b3Sin( alpha2 ), 0.0f };

			if ( index == 0 )
			{
				draw->DrawSegmentFcn( frameA.p, b3TransformWorldPoint( frameA, vertex1 ), b3_colorCyan, draw->context );
			}

			if ( index == kSliceCount - 1 )
			{
				draw->DrawSegmentFcn( b3TransformWorldPoint( frameA, vertex2 ), frameA.p, b3_colorCyan, draw->context );
			}
			draw->DrawSegmentFcn( b3TransformWorldPoint( frameA, vertex1 ), b3TransformWorldPoint( frameA, vertex2 ), b3_colorCyan,
								  draw->context );
		}

		float twistAngle = b3GetTwistAngle( relQ );
		b3Vec3 p2 = { wedgeRadius * b3Cos( twistAngle ), wedgeRadius * b3Sin( twistAngle ), 0.0f };
		draw->DrawSegmentFcn( frameA.p, b3TransformWorldPoint( frameA, p2 ), b3_colorYellow, draw->context );
	}

	// Swing limit
	if ( joint->enableConeLimit && b3GetConeShape( joint ) != b3_roundCone )
	{
		const float radius = 0.1f * scale;
		b3SphericalConeShape shape = b3GetConeShape( joint );

		for ( int index = 0; index < kSliceCount; ++index )
		{
			float phi1 = 2.0f * ( index + 0 ) / kSliceCount * B3_PI;
			float phi2 = 2.0f * ( index + 1 ) / kSliceCount * B3_PI;
			float angle1 = b3GetConeRadius( joint, shape, b3Cos( phi1 ), b3Sin( phi1 ) );
			float angle2 = b3GetConeRadius( joint, shape, b3Cos( phi2 ), b3Sin( phi2 ) );

			b3Vec3 vertex1 = { radius * b3Sin( angle1 ) * b3Cos( phi1 ), radius * b3Sin( angle1 ) * b3Sin( phi1 ),
							   radius * b3Cos( angle1 ) };
			b3Vec3 vertex2 = { radius * b3Sin( angle2 ) * b3Cos( phi2 ), radius * b3Sin( angle2 ) * b3Sin( phi2 ),
							   radius * b3Cos( angle2 ) };

			draw->DrawSegmentFcn( frameA.p, b3TransformWorldPoint( frameA, vertex1 ), b3_colorCyan, draw->context );
			draw->DrawSegmentFcn( b3TransformWorldPoint( frameA, vertex1 ), b3TransformWorldPoint( frameA, vertex2 ),
								  b3_colorCyan, draw->context );
		}
	}
	else if ( joint->enableConeLimit )
	{
		const float radius = 0.1f * scale;
		float coneRadius = radius * b3Sin( joint->coneAngle );
		float coneHeight = radius * b3Cos( joint->coneAngle );

		for ( int index = 0; index < kSliceCount; ++index )
		{
			float phi1 = 2.0f * ( index + 0 ) / kSliceCount * B3_PI;
			float phi2 = 2.0f * ( index + 1 ) / kSliceCount * B3_PI;

			b3Vec3 vertex1 = { coneRadius * b3Cos( phi1 ), coneRadius * b3Sin( phi1 ), coneHeight };
			b3Vec3 vertex2 = { coneRadius * b3Cos( phi2 ), coneRadius * b3Sin( phi2 ), coneHeight };

			draw->DrawSegmentFcn( frameA.p, b3TransformWorldPoint( frameA, vertex1 ), b3_colorCyan, draw->context );
			draw->DrawSegmentFcn( b3TransformWorldPoint( frameA, vertex1 ), b3TransformWorldPoint( frameA, vertex2 ), b3_colorCyan,
								  draw->context );
		}
	}
}
