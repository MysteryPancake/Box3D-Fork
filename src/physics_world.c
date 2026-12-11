// SPDX-FileCopyrightText: 2025 Erin Catto
// SPDX-License-Identifier: MIT

#include "physics_world.h"

#include "arena_allocator.h"
#include "bitset.h"
#include "body.h"
#include "broad_phase.h"
#include "compound.h"
#include "constraint_graph.h"
#include "contact.h"
#include "core.h"
#include "ctz.h"
#include "hull.h"
#include "island.h"
#include "joint.h"
#include "parallel_for.h"
#include "platform.h"
#include "recording.h"
#include "scheduler.h"
#include "sensor.h"
#include "shape.h"
#include "simd.h"
#include "solver.h"
#include "solver_set.h"

#include "box3d/box3d.h"
#include "box3d/constants.h"

#include <float.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Static_assert( B3_MAX_WORLDS > 0, "must be 1 or more" );
_Static_assert( B3_MAX_WORLDS < UINT16_MAX, "B3_MAX_WORLDS limit exceeded" );

// Worlds live in pages of B3_WORLD_PAGE_SIZE, allocated zeroed when a slot in them is needed and freed when the last
// world in them is destroyed. A page never moves, so a world pointer stays valid while other worlds are created and
// destroyed. Like a static array they are outside the user allocator and b3GetByteCount. Since a page can be freed, the
// *_IsValid functions must not check an id while another thread destroys a world, and only they survive a stale id.
// box3d.natvis indexes the pages with the page size as a literal: keep it in step with this.
#define B3_WORLD_PAGE_SHIFT 6
#define B3_WORLD_PAGE_SIZE ( 1 << B3_WORLD_PAGE_SHIFT )
#define B3_WORLD_PAGE_MASK ( B3_WORLD_PAGE_SIZE - 1 )
#define B3_WORLD_PAGE_COUNT ( ( B3_MAX_WORLDS + B3_WORLD_PAGE_MASK ) >> B3_WORLD_PAGE_SHIFT )
b3World* b3_worldPages[B3_WORLD_PAGE_COUNT];
static uint8_t b3_pageWorldCounts[B3_WORLD_PAGE_COUNT]; // slots in use in each page
// The generation the slots of a page start from when it is allocated, so ids from before it was freed stay invalid
static uint16_t b3_pageGenerations[B3_WORLD_PAGE_COUNT];
b3AtomicInt b3_worldCount;
int b3_maxWorldCount;

// The slot of a world index whose page is allocated
static inline b3World* b3WorldSlot( int index )
{
	B3_ASSERT( 0 <= index && index < B3_MAX_WORLDS && b3_worldPages[index >> B3_WORLD_PAGE_SHIFT] != NULL );
	return b3_worldPages[index >> B3_WORLD_PAGE_SHIFT] + ( index & B3_WORLD_PAGE_MASK );
}

// The slot of any world index, or NULL when it is out of range or its page is not allocated
static inline b3World* b3TryGetWorldSlot( int index )
{
	if ( index < 0 || B3_MAX_WORLDS <= index )
	{
		return NULL;
	}

	b3World* page = b3_worldPages[index >> B3_WORLD_PAGE_SHIFT];
	return page != NULL ? page + ( index & B3_WORLD_PAGE_MASK ) : NULL;
}

const b3HullData* b3AddHullToDatabase( b3World* world, const b3HullData* src )
{
	b3HullMap* database = world->hullDatabase;

	// Compare by content to de-duplicate. Not trusting the hash.
	b3HullMap_itr itr = b3HullMap_get( database, src );
	if ( b3HullMap_is_end( itr ) == false )
	{
		// Bump reference count.
		itr.data->val += 1;
		return itr.data->key;
	}

	b3HullData* clone = b3CloneHull( src );
	B3_ASSERT( clone != NULL );

	// Start with reference count of 1.
	b3HullMap_insert( database, clone, 1 );
	return clone;
}

const b3HullData* b3AddOwnedHullToDatabase( b3World* world, b3HullData* owned )
{
	b3HullMap* database = world->hullDatabase;

	b3HullMap_itr itr = b3HullMap_get( database, owned );
	if ( b3HullMap_is_end( itr ) == false )
	{
		itr.data->val += 1;
		b3DestroyHull( owned );
		return itr.data->key;
	}

	// Take ownership of input hull.
	b3HullMap_insert( database, owned, 1 );
	return owned;
}

void b3RemoveHullFromDatabase( b3World* world, const b3HullData* data )
{
	b3HullMap* database = world->hullDatabase;

	b3HullMap_itr itr = b3HullMap_get( database, data );
	B3_ASSERT( b3HullMap_is_end( itr ) == false );

	if ( --itr.data->val == 0 )
	{
		// Erase through the iterator we already have so the lookup runs once.
		b3HullData* owned = (b3HullData*)itr.data->key;
		b3HullMap_erase_itr( database, itr );
		b3DestroyHull( owned );
	}
}

b3World* b3GetUnlockedWorldFromId( b3WorldId id )
{
	B3_ASSERT( 1 <= id.index1 && id.index1 <= B3_MAX_WORLDS );
	b3World* world = b3WorldSlot( id.index1 - 1 );
	B3_ASSERT( id.index1 == world->worldId + 1 );
	B3_ASSERT( id.generation == world->generation );

	// A world accessed from an id should not be locked
	if ( world->locked )
	{
		B3_ASSERT( false );
		return NULL;
	}
	return world;
}

b3World* b3GetWorldFromId( b3WorldId id )
{
	B3_ASSERT( 1 <= id.index1 && id.index1 <= B3_MAX_WORLDS );
	b3World* world = b3WorldSlot( id.index1 - 1 );
	B3_ASSERT( id.index1 == world->worldId + 1 );
	B3_ASSERT( id.generation == world->generation );
	return world;
}

b3World* b3GetWorld( int index )
{
	B3_ASSERT( 0 <= index && index < B3_MAX_WORLDS );
	b3World* world = b3WorldSlot( index );
	B3_ASSERT( world->worldId == index );
	return world;
}

b3World* b3GetUnlockedWorld( int index )
{
	B3_ASSERT( 0 <= index && index < B3_MAX_WORLDS );
	b3World* world = b3WorldSlot( index );
	B3_ASSERT( world->worldId == index );
	if ( world->locked )
	{
		B3_ASSERT( false );
		return NULL;
	}

	return world;
}

static void* b3DefaultAddTaskFcn( b3TaskCallback* task, void* taskContext, void* userContext, b3TaskType taskType )
{
	B3_UNUSED( userContext, taskType );
	task( taskContext );
	return NULL;
}

static void b3DefaultFinishTaskFcn( void* userTask, void* userContext )
{
	B3_UNUSED( userTask );
	B3_UNUSED( userContext );
}

static float b3DefaultFrictionCallback( float frictionA, uint64_t materialA, float frictionB, uint64_t materialB )
{
	B3_UNUSED( materialA, materialB );
	return sqrtf( frictionA * frictionB );
}

static float b3DefaultRestitutionCallback( float restitutionA, uint64_t materialA, float restitutionB, uint64_t materialB )
{
	B3_UNUSED( materialA, materialB );
	return b3MaxFloat( restitutionA, restitutionB );
}

static void b3CreateWorkerContexts( b3World* world )
{
	b3Array_Resize( world->taskContexts, world->workerCount );
	b3Array_MemZero( world->taskContexts );

	b3Array_Resize( world->sensorTaskContexts, world->workerCount );
	b3Array_MemZero( world->sensorTaskContexts );

	for ( int i = 0; i < world->workerCount; ++i )
	{
		world->taskContexts.data[i].arena = b3CreateArena( 128 * 1024 );
		b3Array_Reserve( world->taskContexts.data[i].sensorHits, 8 );
		b3Array_Reserve( world->taskContexts.data[i].pairKeys, 64 );
		world->taskContexts.data[i].contactStateBitSet = b3CreateBitSet( 1024 );
		world->taskContexts.data[i].hitEventBitSet = b3CreateBitSet( 1024 );
		world->taskContexts.data[i].hasHitEvents = false;
		world->taskContexts.data[i].impulseEventBitSet = b3CreateBitSet( 1024 );
		world->taskContexts.data[i].hasImpulseEvents = false;
		world->taskContexts.data[i].jointStateBitSet = b3CreateBitSet( 1024 );
		world->taskContexts.data[i].awakeIslandBitSet = b3CreateBitSet( 256 );
		world->taskContexts.data[i].splitIslandId = B3_NULL_INDEX;

		world->sensorTaskContexts.data[i].eventBits = b3CreateBitSet( 128 );
	}
}

static void b3DestroyWorkerContexts( b3World* world )
{
	for ( int i = 0; i < world->workerCount; ++i )
	{
		b3DestroyArena( &world->taskContexts.data[i].arena );
		b3Array_Destroy( world->taskContexts.data[i].sensorHits );
		b3Array_Destroy( world->taskContexts.data[i].pairKeys );
		b3DestroyBitSet( &world->taskContexts.data[i].contactStateBitSet );
		b3DestroyBitSet( &world->taskContexts.data[i].hitEventBitSet );
		b3DestroyBitSet( &world->taskContexts.data[i].impulseEventBitSet );
		b3DestroyBitSet( &world->taskContexts.data[i].jointStateBitSet );
		b3DestroyBitSet( &world->taskContexts.data[i].awakeIslandBitSet );

		b3DestroyBitSet( &world->sensorTaskContexts.data[i].eventBits );
	}

	b3Array_Destroy( world->taskContexts );
	b3Array_Destroy( world->sensorTaskContexts );
}

b3WorldId b3CreateWorld( const b3WorldDef* def )
{
	B3_CHECK_DEF( def );
	B3_CHECK_INPUT_RETURN( b3IsValidVec3( def->gravity ), (b3WorldId){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidFloat( def->restitutionThreshold ), (b3WorldId){ 0 } );
	B3_CHECK_INPUT_RETURN( def->restitutionIterations >= 0, (b3WorldId){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidFloat( def->hitEventThreshold ), (b3WorldId){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidFloat( def->contactHertz ), (b3WorldId){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidFloat( def->contactDampingRatio ), (b3WorldId){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidFloat( def->contactSpeed ), (b3WorldId){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidFloat( def->maximumLinearSpeed ) && def->maximumLinearSpeed > 0.0f, (b3WorldId){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidFloat( def->isotropicInertiaTolerance ), (b3WorldId){ 0 } );

	B3_ASSERT( B3_LINEAR_SLOP <= B3_MESH_REST_OFFSET );
	B3_ASSERT( B3_MESH_REST_OFFSET < B3_SPECULATIVE_DISTANCE );

	// The lowest free slot. A page's slots are only scanned when it has one free.
	int worldId = B3_NULL_INDEX;
	for ( int pageIndex = 0; pageIndex < B3_WORLD_PAGE_COUNT; ++pageIndex )
	{
		int pageStart = pageIndex << B3_WORLD_PAGE_SHIFT;
		int slotCount = b3MinInt( B3_WORLD_PAGE_SIZE, B3_MAX_WORLDS - pageStart );
		if ( b3_pageWorldCounts[pageIndex] == slotCount )
		{
			continue;
		}

		b3World* page = b3_worldPages[pageIndex];
		if ( page == NULL )
		{
			page = calloc( B3_WORLD_PAGE_SIZE, sizeof( b3World ) );
			if ( page == NULL )
			{
				b3Log( "out of memory allocating a page of worlds" );
				B3_ASSERT( false );
				return (b3WorldId){ 0 };
			}

			for ( int i = 0; i < B3_WORLD_PAGE_SIZE; ++i )
			{
				page[i].generation = b3_pageGenerations[pageIndex];
			}

			// Stored before any id in it is handed out
			b3_worldPages[pageIndex] = page;
		}

		int slot = 0;
		while ( page[slot].inUse )
		{
			slot += 1;
		}

		B3_ASSERT( slot < slotCount );
		b3_pageWorldCounts[pageIndex] += 1;
		worldId = pageStart + slot;
		break;
	}

	if ( worldId == B3_NULL_INDEX )
	{
		b3Log( "B3_MAX_WORLDS of %d exceeded!!!", B3_MAX_WORLDS );
		B3_ASSERT( worldId != B3_NULL_INDEX );
		return (b3WorldId){ 0 };
	}

	// b3Log( "b3_lengthUnitsPerMeter = %g", b3_lengthUnitsPerMeter );

	int oldCount = b3AtomicFetchAddInt( &b3_worldCount, 1 );
	b3_maxWorldCount = b3MaxInt( b3_maxWorldCount, oldCount + 1 );

	// b3Log( "Created world %d", worldId );

	b3InitializeContactRegisters();

	b3World* world = b3WorldSlot( worldId );
	B3_ASSERT( world->inUse == false );
	uint16_t revision = world->generation;

	memset( world, 0, sizeof( b3World ) );

	world->simdWidth = b3GetSIMDWidth();

	world->worldId = (uint16_t)worldId;
	world->generation = revision;
	world->inUse = true;

	world->stack = b3CreateStack( 2048 );

	for ( int i = 0; i < B3_MAX_MANIFOLDS; ++i )
	{
		world->manifoldAllocators[i] = b3CreateBlockAllocator( ( i + 1 ) * (int)sizeof( b3Manifold ), 0 );
	}
	world->manifoldAllocatorMutex = b3CreateMutex();

	b3CreateBroadPhase( &world->broadPhase, &def->capacity );
	b3CreateGraph( &world->constraintGraph, 16 );

	// pools
	world->bodyIdPool = b3CreateIdPool();

	int bodyCapacity = b3MaxInt( 16, def->capacity.staticBodyCount + def->capacity.dynamicBodyCount );
	b3Array_Reserve( world->bodies, bodyCapacity );
	b3Array_Reserve( world->sleepingSets, 8 );

	// add empty static, active, and disabled body sets
	world->solverSetIdPool = b3CreateIdPool();
	b3SolverSet set = { 0 };

	// static set
	set.setIndex = b3AllocId( &world->solverSetIdPool );
	world->fixedSets[set.setIndex] = set;
	b3Array_Reserve( b3GetSolverSet( world, b3_staticSet )->bodySims, b3MaxInt( 16, def->capacity.staticBodyCount ) );
	B3_ASSERT( b3GetSolverSet( world, b3_staticSet )->setIndex == b3_staticSet );

	// disabled set
	set.setIndex = b3AllocId( &world->solverSetIdPool );
	world->fixedSets[set.setIndex] = set;
	B3_ASSERT( b3GetSolverSet( world, b3_disabledSet )->setIndex == b3_disabledSet );

	// awake set
	set.setIndex = b3AllocId( &world->solverSetIdPool );
	world->fixedSets[set.setIndex] = set;
	b3Array_Reserve( b3GetSolverSet( world, b3_awakeSet )->bodySims, b3MaxInt( 16, def->capacity.dynamicBodyCount ) );
	b3Array_Reserve( b3GetSolverSet( world, b3_awakeSet )->bodyStates, b3MaxInt( 16, def->capacity.dynamicBodyCount ) );
	b3Array_Reserve( b3GetSolverSet( world, b3_awakeSet )->contactIndices, b3MaxInt( 16, def->capacity.contactCount ) );
	B3_ASSERT( b3GetSolverSet( world, b3_awakeSet )->setIndex == b3_awakeSet );

	world->shapeIdPool = b3CreateIdPool();

	int shapeCapacity = b3MaxInt( 16, def->capacity.staticShapeCount + def->capacity.dynamicShapeCount );
	b3Array_Reserve( world->shapes, shapeCapacity );
	b3Array_Reserve( world->fatAABBs, shapeCapacity );

	world->hullDatabase = b3Alloc( sizeof( b3HullMap ) );
	b3HullMap_init( world->hullDatabase );

	world->names = b3CreateNameCache();

	world->contactIdPool = b3CreateIdPool();
	b3Array_Reserve( world->contacts, b3MaxInt( 16, def->capacity.contactCount ) );

	world->jointIdPool = b3CreateIdPool();
	b3Array_Reserve( world->joints, 16 );

	world->islandIdPool = b3CreateIdPool();
	b3Array_Reserve( world->islands, b3MaxInt( 16, def->capacity.dynamicBodyCount ) );

	b3Array_Reserve( world->sensors, 4 );

	b3Array_Reserve( world->bodyMoveEvents, 4 );
	b3Array_Reserve( world->sensorBeginEvents, 4 );
	b3Array_Reserve( world->sensorEndEvents[0], 4 );
	b3Array_Reserve( world->sensorEndEvents[1], 4 );
	b3Array_Reserve( world->contactBeginEvents, 4 );
	b3Array_Reserve( world->contactEndEvents[0], 4 );
	b3Array_Reserve( world->contactEndEvents[1], 4 );
	b3Array_Reserve( world->contactHitEvents, 4 );
	b3Array_Reserve( world->contactImpulseEvents, 4 );
	world->enableContactImpulseEvents = false;
	world->preCollideSweep = false;
	world->preCollideTime = 0.0f;
	b3Array_Reserve( world->jointEvents, 4 );
	world->endEventArrayIndex = 0;

	world->stepIndex = 0;
	world->splitIslandId = B3_NULL_INDEX;
	world->gravity = def->gravity;
	world->hitEventThreshold = def->hitEventThreshold;
	world->restitutionThreshold = def->restitutionThreshold;
	world->restitutionIterations = b3ClampInt( def->restitutionIterations, 0, B3_MAX_RESTITUTION_ITERATIONS );
	world->enableRestitutionPropagation = def->enableRestitutionPropagation;
	world->maxLinearSpeed = def->maximumLinearSpeed;
	world->isotropicInertiaTolerance = b3ClampFloat( def->isotropicInertiaTolerance, 0.0f, 1.0f );
	world->contactSpeed = def->contactSpeed;
	world->contactHertz = def->contactHertz;
	world->contactDampingRatio = def->contactDampingRatio;
	world->contactRecycleDistance = B3_CONTACT_RECYCLE_DISTANCE;

	if ( def->frictionCallback == NULL )
	{
		world->frictionCallback = b3DefaultFrictionCallback;
	}
	else
	{
		world->frictionCallback = def->frictionCallback;
	}

	if ( def->restitutionCallback == NULL )
	{
		world->restitutionCallback = b3DefaultRestitutionCallback;
	}
	else
	{
		world->restitutionCallback = def->restitutionCallback;
	}

	world->enableSleep = def->enableSleep;
	world->locked = false;
	world->enableWarmStarting = true;
	world->enableContinuous = def->enableContinuous;
	world->enableSpeculative = true;
	world->useScheduler = false;
	world->userData = def->userData;

	if ( def->workerCount > 0 && def->enqueueTask != NULL )
	{
		// External task system
		world->workerCount = b3MinInt( def->workerCount, B3_MAX_WORKERS );
		world->enqueueTaskFcn = def->enqueueTask;
		world->finishTaskFcn = def->finishTask;
		world->userTaskContext = def->userTaskContext;
		world->scheduler = NULL;
	}
	else if ( def->workerCount > 1 )
	{
		// Built-in scheduler, created on the first b3World_Step
		world->workerCount = b3MinInt( def->workerCount, B3_MAX_WORKERS );
		world->useScheduler = true;
		world->scheduler = NULL;
		world->enqueueTaskFcn = b3SchedulerEnqueueTask;
		world->finishTaskFcn = b3SchedulerFinishTask;
		world->userTaskContext = NULL;
	}
	else
	{
		// Serial fallback
		world->workerCount = 1;
		world->enqueueTaskFcn = b3DefaultAddTaskFcn;
		world->finishTaskFcn = b3DefaultFinishTaskFcn;
		world->userTaskContext = NULL;
		world->scheduler = NULL;
	}

	b3CreateWorkerContexts( world );

	world->stepContext = b3AllocZero( sizeof( b3StepContext ) );

	if ( world->finishTaskFcn == NULL )
	{
		world->stepContext->batchSemaphore = b3CreateSemaphore( 0 );
		world->stepContext->treeSemaphore = b3CreateSemaphore( 0 );
	}

	world->debugBodySet = b3CreateBitSet( 256 );
	world->debugJointSet = b3CreateBitSet( 256 );
	world->debugContactSet = b3CreateBitSet( 256 );
	world->debugIslandSet = b3CreateBitSet( 256 );
	world->createDebugShape = def->createDebugShape;
	world->destroyDebugShape = def->destroyDebugShape;
	world->userDebugShapeContext = def->userDebugShapeContext;

	// add one to worldId so that 0 represents a null b3WorldId
	return (b3WorldId){ (uint16_t)( worldId + 1 ), world->generation };
}

void b3DestroyWorld( b3WorldId worldId )
{
	// A stale id or a second destroy must not free the slot again
	b3World* slot = b3TryGetWorldSlot( worldId.index1 - 1 );
	if ( slot == NULL || slot->inUse == false || slot->generation != worldId.generation )
	{
		B3_ASSERT( false );
		return;
	}

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	b3AtomicFetchAddInt( &b3_worldCount, -1 );

	world->locked = true;

	// Detach any recording before teardown. The user owns and frees the recording buffer.
	b3StopRecordingInternal( world );

	if ( world->scheduler != NULL )
	{
		b3DestroyScheduler( world->scheduler );
		world->scheduler = NULL;
	}

	if ( world->stepContext->batchSemaphore != NULL )
	{
		b3DestroySemaphore( world->stepContext->batchSemaphore );
		b3DestroySemaphore( world->stepContext->treeSemaphore );
	}

	b3Free( world->stepContext, sizeof( b3StepContext ) );
	world->stepContext = NULL;

	b3DestroyBitSet( &world->debugBodySet );
	b3DestroyBitSet( &world->debugJointSet );
	b3DestroyBitSet( &world->debugContactSet );
	b3DestroyBitSet( &world->debugIslandSet );

	b3DestroyWorkerContexts( world );

	b3Array_Destroy( world->bodyMoveEvents );
	b3Array_Destroy( world->preCollideBodies );
	b3Array_Destroy( world->sensorBeginEvents );
	b3Array_Destroy( world->sensorEndEvents[0] );
	b3Array_Destroy( world->sensorEndEvents[1] );
	b3Array_Destroy( world->contactBeginEvents );
	b3Array_Destroy( world->contactEndEvents[0] );
	b3Array_Destroy( world->contactEndEvents[1] );
	b3Array_Destroy( world->contactHitEvents );
	b3Array_Destroy( world->contactImpulseEvents );
	b3Array_Destroy( world->jointEvents );

	int sensorCount = world->sensors.count;
	for ( int i = 0; i < sensorCount; ++i )
	{
		b3Array_Destroy( world->sensors.data[i].hits );
		b3Array_Destroy( world->sensors.data[i].overlaps1 );
		b3Array_Destroy( world->sensors.data[i].overlaps2 );
	}

	b3Array_Destroy( world->sensors );
	b3Array_Destroy( world->bodies );

	int shapeCapacity = world->shapes.count;
	b3Shape* shapes = world->shapes.data;
	for ( int i = 0; i < shapeCapacity; ++i )
	{
		b3Shape* shape = shapes + i;
		if ( shape->id != B3_NULL_INDEX )
		{
			b3DestroyShapeAllocations( world, shapes + i );
		}
	}

	int contactCapacity = world->contacts.count;
	b3Contact* contacts = world->contacts.data;
	for ( int i = 0; i < contactCapacity; ++i )
	{
		b3Contact* contact = contacts + i;
		if ( contact->contactId != B3_NULL_INDEX )
		{
			if ( contact->flags & b3_simMeshContact )
			{
				b3Array_Destroy( contact->meshContact.triangleCache );
			}
		}
	}

	// Destroying every shape above released all hull references, so the database is empty.
	B3_ASSERT( b3HullMap_size( (b3HullMap*)world->hullDatabase ) == 0 );
	b3HullMap_cleanup( world->hullDatabase );
	b3Free( world->hullDatabase, sizeof( b3HullMap ) );
	world->hullDatabase = NULL;

	b3DestroyNameCache( &world->names );

	b3Array_Destroy( world->shapes );
	b3Array_Destroy( world->fatAABBs );
	b3Array_Destroy( world->contacts );
	b3Array_Destroy( world->joints );

	for ( int i = 0; i < world->islands.count; ++i )
	{
		b3Array_Destroy( world->islands.data[i].bodies );
		b3Array_Destroy( world->islands.data[i].contacts );
		b3Array_Destroy( world->islands.data[i].joints );
	}
	b3Array_Destroy( world->islands );

	// Destroy solver sets
	int setCapacity = b3GetSolverSetCount( world );
	for ( int i = 0; i < setCapacity; ++i )
	{
		b3SolverSet* set = b3GetSolverSet( world, i );
		if ( set->setIndex != B3_NULL_INDEX )
		{
			b3DestroySolverSet( world, i );
		}
	}

	b3Array_Destroy( world->sleepingSets );

	b3DestroyGraph( &world->constraintGraph );
	b3DestroyBroadPhase( &world->broadPhase );

	b3DestroyIdPool( &world->bodyIdPool );
	b3DestroyIdPool( &world->shapeIdPool );
	b3DestroyIdPool( &world->contactIdPool );
	b3DestroyIdPool( &world->jointIdPool );
	b3DestroyIdPool( &world->islandIdPool );
	b3DestroyIdPool( &world->solverSetIdPool );

	for ( int i = 0; i < B3_MAX_MANIFOLDS; ++i )
	{
		b3DestroyBlockAllocator( world->manifoldAllocators + i );
	}
	b3DestroyMutex( world->manifoldAllocatorMutex );

	b3DestroyStack( &world->stack );

	// Wipe world but preserve generation
	uint16_t generation = world->generation;
	memset( world, 0, sizeof( b3World ) );
	world->generation = generation + 1;

	// Free the page with its last world
	int pageIndex = ( worldId.index1 - 1 ) >> B3_WORLD_PAGE_SHIFT;
	b3_pageWorldCounts[pageIndex] -= 1;
	if ( b3_pageWorldCounts[pageIndex] == 0 )
	{
		// Every slot started from the page's generation and only counts up from it, so the newest is the one furthest
		// ahead, measured with wraparound
		b3World* page = b3_worldPages[pageIndex];
		uint16_t startGeneration = b3_pageGenerations[pageIndex];
		uint16_t maxAdvance = 0;
		for ( int i = 0; i < B3_WORLD_PAGE_SIZE; ++i )
		{
			uint16_t advance = (uint16_t)( page[i].generation - startGeneration );
			maxAdvance = advance > maxAdvance ? advance : maxAdvance;
		}

		b3_pageGenerations[pageIndex] = (uint16_t)( startGeneration + maxAdvance );
		b3_worldPages[pageIndex] = NULL;
		free( page );
	}

	// b3Log( "Destroyed world %d", worldId.index1 - 1 );
}

int b3GetWorldCount( void )
{
	return b3AtomicLoadInt( &b3_worldCount );
}

int b3GetMaxWorldCount( void )
{
	return b3_maxWorldCount;
}

// Issues T0 prefetches across the cache lines of a b3Contact (216 B / 4 lines).
// Used to hide the random-access latency of contact lookups while we work on an
// earlier index.
// Stage 1: the contact
static inline void b3PrefetchContactHeader( const b3Contact* contact )
{
	b3PrefetchRange( contact, (int)sizeof( b3Contact ) );
}

// Stage 2: requires the contact header. Prefetch the body sims, the fat AABBs, and the single manifold.
static inline void b3PrefetchContactData( const b3Contact* contact, const b3BodySim* awakeSims, const b3BodySim* staticSims,
										  const b3AABB* fatAABBs )
{
	// Contacts that are not recycled read and write the manifold in the narrow phase
	if ( contact->manifoldCount == 1 && ( contact->flags & b3_simRecycleHint ) == 0 )
	{
		b3PrefetchRange( contact->manifolds, (int)sizeof( b3Manifold ) );
	}

	int encodedA = contact->encodedBodySimA;
	int encodedB = contact->encodedBodySimB;

	if ( encodedA >= 0 )
	{
		b3Prefetch( awakeSims + encodedA );
	}
	else if ( b3IsStaticSimIndex( encodedA ) )
	{
		b3Prefetch( staticSims - encodedA - 2 );
	}

	if ( encodedB >= 0 )
	{
		b3Prefetch( awakeSims + encodedB );
	}
	else if ( b3IsStaticSimIndex( encodedB ) )
	{
		b3Prefetch( staticSims - encodedB - 2 );
	}

	b3Prefetch( fatAABBs + contact->shapeIdA );
	b3Prefetch( fatAABBs + contact->shapeIdB );
}

static inline b3BodySim* b3ResolveContactBodySim( b3World* world, b3BodySim* awakeSims, b3BodySim* staticSims, int encodedIndex,
												  int bodyId )
{
	if ( encodedIndex >= 0 )
	{
		return awakeSims + encodedIndex;
	}

	if ( b3IsStaticSimIndex( encodedIndex ) )
	{
		return staticSims - encodedIndex - 2;
	}

	b3Body* body = b3Array_Get( world->bodies, bodyId );
	b3SolverSet* set = b3GetSolverSet( world, body->setIndex );
	return b3Array_Get( set->bodySims, body->localIndex );
}

// The velocity a body would move at by the end of a step of timeStep: its own plus what the step's gravity and the
// force applied to it so far add if it is dynamic. Zero for a static or sleeping body (encodedIndex < 0), which has no
// state in the awake set.
static b3Vec3 b3SweepVelocity( const b3World* world, const b3BodyState* awakeStates, const b3BodySim* sim,
							   int encodedIndex, float timeStep )
{
	if ( encodedIndex < 0 )
	{
		return b3Vec3_zero;
	}

	b3Vec3 v = awakeStates[encodedIndex].linearVelocity;
	if ( sim->invMass > 0.0f )
	{
		v = b3MulAdd( v, timeStep * sim->gravityScale, world->gravity );
		v = b3MulAdd( v, timeStep * sim->invMass, sim->force );
	}
	return v;
}

// b3World_EnablePreCollideSweep: for a contact of a marked body whose two bodies close by more than the speculative
// distance over timeStep, the shift of B, relative to A, to where the two would first touch within it, and their
// whole relative motion over timeStep. False if the contact is left to the usual update: neither body is marked, B is
// not convex, the motion is short, or the two would not meet within timeStep.
static bool b3SweepContactShift( const b3World* world, const b3BodyState* awakeStates, b3Shape* shapeA,
								 const b3BodySim* bodySimA, int encodedA, b3Shape* shapeB, const b3BodySim* bodySimB,
								 int encodedB, int childIndex, float timeStep, b3Vec3* shift, b3Vec3* motionOut )
{
	if ( ( ( bodySimA->flags | bodySimB->flags ) & b3_preCollide ) == 0 )
	{
		return false;
	}

	b3ShapeType typeB = shapeB->type;
	if ( typeB != b3_sphereShape && typeB != b3_capsuleShape && typeB != b3_hullShape )
	{
		return false;
	}

	b3Vec3 vA = b3SweepVelocity( world, awakeStates, bodySimA, encodedA, timeStep );
	b3Vec3 vB = b3SweepVelocity( world, awakeStates, bodySimB, encodedB, timeStep );
	b3Vec3 motion = b3MulSV( timeStep, b3Sub( vB, vA ) );
	if ( b3LengthSquared( motion ) <= B3_SPECULATIVE_DISTANCE * B3_SPECULATIVE_DISTANCE )
	{
		return false;
	}

	// A held still and B translated by the relative motion, relative to A's origin.
	b3WorldTransform xfA = bodySimA->transform;
	b3WorldTransform xfB = bodySimB->transform;
	b3Vec3 centerA = b3RotateVector( xfA.q, bodySimA->localCenter );
	b3Vec3 centerB = b3Add( b3SubPos( xfB.p, xfA.p ), b3RotateVector( xfB.q, bodySimB->localCenter ) );
	b3Sweep sweepA = { bodySimA->localCenter, centerA, centerA, xfA.q, xfA.q };
	b3Sweep sweepB = { bodySimB->localCenter, centerB, b3Add( centerB, motion ), xfB.q, xfB.q };

	// A compound's contact is with one child: sweep against that one only, or a hit on another child would move B
	// away from this one.
	b3Shape childShapeA;
	if ( shapeA->type == b3_compoundShape )
	{
		b3ChildShape child = b3GetCompoundChild( shapeA->compound, childIndex );
		childShapeA = *shapeA;
		childShapeA.type = child.type;
		if ( child.type == b3_capsuleShape )
		{
			childShapeA.capsule = child.capsule;
		}
		else if ( child.type == b3_hullShape )
		{
			childShapeA.hull = child.hull;
		}
		else if ( child.type == b3_meshShape )
		{
			childShapeA.mesh = child.mesh;
		}
		else
		{
			childShapeA.sphere = child.sphere;
		}
		shapeA = &childShapeA;
		sweepA = b3MakeCompoundChildSweep( (b3Transform){ b3Vec3_zero, xfA.q }, child.transform );
	}

	b3TOIOutput output = b3ShapeTimeOfImpact( shapeA, shapeB, &sweepA, &sweepB, 1.0f );
	if ( output.state != b3_toiStateHit || output.fraction <= 0.0f || output.fraction >= 1.0f )
	{
		return false;
	}

	*shift = b3MulSV( output.fraction, motion );
	*motionOut = motion;
	return true;
}

static void b3CollideTask( int startIndex, int endIndex, int workerIndex, void* context )
{
	b3TracyCZoneNC( collide_task, "Collide Task", b3_colorDodgerBlue, true );

	b3StepContext* stepContext = (b3StepContext*)context;
	b3World* world = stepContext->world;
	b3ConstraintGraph* graph = &world->constraintGraph;
	b3TaskContext* taskContext = world->taskContexts.data + workerIndex;
	int* contactIndices = stepContext->awakeContactIndices;
	b3Contact* contacts = world->contacts.data;
	b3Shape* shapes = world->shapes.data;
	const b3AABB* fatAABBs = world->fatAABBs.data;
	b3BodySim* awakeSims = b3GetSolverSet( world, b3_awakeSet )->bodySims.data;
	b3BodySim* staticSims = b3GetSolverSet( world, b3_staticSet )->bodySims.data;
	const b3BodyState* awakeStates = b3GetSolverSet( world, b3_awakeSet )->bodyStates.data;
	// The last b3World_Collide's time, in its step too: a step shorter than it (sub-stepping by the caller) still
	// keeps the contact it found.
	float sweepTime = world->preCollideSweep ? world->preCollideTime : 0.0f;

	B3_ASSERT( startIndex < endIndex );

	float recycleDistance = world->contactRecycleDistance;
	float speculativeDistance = B3_SPECULATIVE_DISTANCE;
	float recycleDistanceNonTouching = b3MinFloat( recycleDistance, speculativeDistance );

	// Touching contacts are in the constraint graph and the contact solver prepare stage
	// updates recycled manifolds. This only works if the solver runs.
	bool deferRecycledUpdate = stepContext->solveSkipped == false;

	// Two stage prefetch. The header is prefetched first so the second stage can read
	// the manifold count, body sim indices, and shape ids.
	const int headerPrefetchDistance = 8;
	const int dataPrefetchDistance = 4;

	for ( int i = startIndex; i < endIndex; ++i )
	{
		if ( i + headerPrefetchDistance < endIndex )
		{
			b3PrefetchContactHeader( contacts + contactIndices[i + headerPrefetchDistance] );
		}

		if ( i + dataPrefetchDistance < endIndex )
		{
			b3PrefetchContactData( contacts + contactIndices[i + dataPrefetchDistance], awakeSims, staticSims, fatAABBs );
		}

		int contactIndex = contactIndices[i];
		B3_ASSERT( contactIndex < world->contacts.count );

		b3Contact* contact = contacts + contactIndex;
		B3_VALIDATE( contact->contactId == contactIndex );

		int shapeIdA = contact->shapeIdA;
		int shapeIdB = contact->shapeIdB;

		// Do proxies still overlap? A swept pair's do not: b3World_Collide keeps it for the application to read, and the
		// step destroys it.
		bool keepApart = stepContext->collideOnly && sweepTime > 0.0f;
		bool overlap = keepApart || b3OverlapV( fatAABBs + shapeIdA, fatAABBs + shapeIdB );
		if ( overlap == false )
		{
			// This contact will be destroyed
			contact->flags |= b3_simDisjoint;
			contact->flags &= ~b3_simTouchingFlag;
			b3SetBit( &taskContext->contactStateBitSet, contactIndex );
			continue;
		}

		b3Shape* shapeA = shapes + shapeIdA;
		b3Shape* shapeB = shapes + shapeIdB;

		// Update contact respecting shape/body order (A,B)
		int encodedA = contact->encodedBodySimA;
		int encodedB = contact->encodedBodySimB;
		b3BodySim* bodySimA = b3ResolveContactBodySim( world, awakeSims, staticSims, encodedA, contact->edges[0].bodyId );
		b3BodySim* bodySimB = b3ResolveContactBodySim( world, awakeSims, staticSims, encodedB, contact->edges[1].bodyId );

		bool wasTouching = ( contact->flags & b3_simTouchingFlag );

		b3WorldTransform transformA = bodySimA->transform;
		b3WorldTransform transformB = bodySimB->transform;

		// This is really just needed for mesh collision to prevent tunneling.
		bool isFast = ( ( bodySimA->flags | bodySimB->flags ) & b3_isFast ) != 0;

		float recycleTolerance = wasTouching ? recycleDistance : recycleDistanceNonTouching;

		// A swept contact is made again every update: its points depend on the bodies' velocities too.
		b3Vec3 sweepShift = b3Vec3_zero;
		b3Vec3 sweepMotion = b3Vec3_zero;
		bool swept = sweepTime > 0.0f && b3SweepContactShift( world, awakeStates, shapeA, bodySimA, encodedA, shapeB,
															 bodySimB, encodedB, contact->childIndex, sweepTime, &sweepShift,
															 &sweepMotion );

		// Contact recycling optimization. Please cite this library if you use this optimization.
		// This is inspired by persistent contact manifolds used in some physics engines, such as PhysX.
		// However, this allows larger relative motion and has fewer tuning parameters (just one).
		if ( swept == false && isFast == false && recycleDistance > 0.0f && ( contact->flags & b3_relativeTransformValid ) &&
			 ( contact->flags & b3_contactRecycleFlag ) )
		{
			// The scalar part of b3InvMulQuat is just the quaternion dot product.
			// cos(relative_angle/2) = scalar(conj(q1) * q2) = dot(q1, q2)
			// A small relative angle means this value is close to 1. Need to use abs or square
			// due to double cover.
			float angleA = b3DotQuat( transformA.q, contact->cachedRotationA );
			float angleB = b3DotQuat( transformB.q, contact->cachedRotationB );
			float angularDistance = b3MinFloat( angleA * angleA, angleB * angleB );

			b3Transform xf = b3InvMulWorldTransforms( transformA, transformB );
			b3Transform xfc = contact->cachedRelativePose;
			b3Vec3 maxExtentA = b3IsStaticSimIndex( encodedA ) ? b3Vec3_zero : bodySimA->maxExtent;
			b3Vec3 maxExtentB = b3IsStaticSimIndex( encodedB ) ? b3Vec3_zero : bodySimB->maxExtent;
			b3Vec3 maxExtent = b3Max( maxExtentA, maxExtentB );

			// Variation of Conservative Advancement
			// distance + 2 * length(modified_cross(|qr.v|, maxExtent)) < recycleTolerance.
			// 2*|qr.v| == 2*|sin(theta/2)| ~= theta for small angles.
			float distSquared = b3DistanceSquared( xf.p, xfc.p );

			if ( angularDistance > B3_CONTACT_RECYCLE_ANGULAR_DISTANCE && distSquared < recycleTolerance * recycleTolerance )
			{
				float distance = sqrtf( distSquared );
				float slack = recycleTolerance - distance;

				// qr = inv( inv(qA0) * qB0 ) * inv(qA) * qB
				//    = inv(qB0) * qA0 * inv(qA) * qB
				// Suppose A is static
				// qr = inv(qB0) * qA0 * inv(qA0) * qB
				//    = inv(qB0) * qB
				// qB = qB0 * qr
				// Therefore qr is associated with the local angular velocity of body B when A is static.
				b3Quat qr = b3InvMulQuat( xfc.q, xf.q );
				b3Vec3 arc = b3ModifiedCross( b3Abs( qr.v ), maxExtent );

				float arcSq = 4.0f * b3LengthSquared( arc );
				if ( arcSq < slack * slack )
				{
					contact->flags |= b3_simRecycleHint;

					int manifoldCount = contact->manifoldCount;
					if ( manifoldCount > 0 )
					{
						if ( deferRecycledUpdate )
						{
							// The contact solver updates the separation while it loads the manifolds.
							// This avoids touching the manifolds in the narrow phase.
							contact->flags |= b3_simRecycled;
						}
						else
						{
							b3UpdateRecycledManifolds( contact, bodySimA, bodySimB );
						}
					}

					// Diagnostics
					taskContext->recycledContactCount += 1;
					int bucketIndex = b3MinInt( manifoldCount, B3_MAX_MANIFOLDS );
					if ( bucketIndex > 0 )
					{
						taskContext->manifoldCounts[bucketIndex - 1] += 1;
					}

					// Contact is recycled. This also skips updating other aspects of the contact
					// such as material parameters.
					continue;
				}
			}
		}

		// Caching for contact recycling.
		contact->flags &= ~( b3_simRecycled | b3_simRecycleHint );
		contact->cachedRotationA = transformA.q;
		contact->cachedRotationB = transformB.q;
		contact->cachedRelativePose = b3InvMulWorldTransforms( transformA, transformB );

		// A swept manifold's anchors are from where the bodies meet, not from these poses, so the next update makes
		// it again rather than recycling it.
		if ( swept == false )
		{
			contact->flags |= b3_relativeTransformValid;
		}
		else
		{
			contact->flags &= ~b3_relativeTransformValid;
		}

		// This updates solid contacts
		bool touching;
		bool apart = false;
		if ( swept )
		{
			// The manifold where the two first touch, its separations moved back to the bodies' poses now: what
			// b3World_Collide leaves for the application to read. A step leaves a point that close as it is, as the
			// usual update keeps a point within the speculative distance. It moves any other further back than the
			// bodies can close in the step: the whole motion at the step's end velocity, plus what gravity alone adds
			// (the motion leaves out gravity both bodies share, which a support can take from one of them). So the
			// speculative bias keeps the solver off it in every substep, the bodies move as they would without the
			// sweep (a fast body sinks in and is pushed out after the step, as in Bullet), and the contact stays
			// touching. The anchors are kept: they are relative to the centers of mass, so they hold where the two
			// will meet.
			float gravityReach = 0.0f;
			if ( stepContext->collideOnly == false )
			{
				float scale = b3MaxFloat( bodySimA->invMass > 0.0f ? bodySimA->gravityScale : 0.0f,
										  bodySimB->invMass > 0.0f ? bodySimB->gravityScale : 0.0f );
				gravityReach = b3MaxFloat( scale, 0.0f ) * b3Length( world->gravity ) * sweepTime * sweepTime;
			}
			b3WorldTransform sweptB = bodySimB->transform;
			sweptB.p = b3OffsetPos( sweptB.p, sweepShift );

			// A mesh or height field gathers its triangles around B's bounds, so those move too. In a copy, as other
			// tasks read the shape.
			b3Shape movedShapeB = *shapeB;
			movedShapeB.aabb.lowerBound = b3Add( movedShapeB.aabb.lowerBound, sweepShift );
			movedShapeB.aabb.upperBound = b3Add( movedShapeB.aabb.upperBound, sweepShift );
			touching = b3UpdateContact( world, workerIndex, contact, shapeA, bodySimA->localCenter, &bodySimA->transform,
										&movedShapeB, bodySimB->localCenter, &sweptB, isFast, &taskContext->arena );

			apart = true;
			for ( int manifoldIndex = 0; manifoldIndex < contact->manifoldCount; ++manifoldIndex )
			{
				b3Manifold* manifold = contact->manifolds + manifoldIndex;
				float closing = b3Dot( sweepShift, manifold->normal );
				float reach = gravityReach - b3Dot( sweepMotion, manifold->normal );
				for ( int pointIndex = 0; pointIndex < manifold->pointCount; ++pointIndex )
				{
					b3ManifoldPoint* mp = manifold->points + pointIndex;
					float now = mp->separation - closing;
					bool kept = stepContext->collideOnly || now < speculativeDistance;
					mp->separation = kept ? now : now + reach;
					apart = apart && now >= speculativeDistance;
				}
			}
		}
		else
		{
			touching = b3UpdateContact( world, workerIndex, contact, shapeA, bodySimA->localCenter, &bodySimA->transform,
										shapeB, bodySimB->localCenter, &bodySimB->transform, isFast, &taskContext->arena );
		}

		int bucketIndex = b3MinInt( contact->manifoldCount, B3_MAX_MANIFOLDS );
		if ( bucketIndex > 0 )
		{
			taskContext->manifoldCounts[bucketIndex - 1] += 1;
		}

		// Update the mesh contact spec
		if ( touching == true && wasTouching == true && ( contact->flags & b3_simMeshContact ) )
		{
			B3_ASSERT( contact->colorIndex != B3_NULL_INDEX );
			B3_ASSERT( 0 <= contact->colorIndex && contact->colorIndex < B3_GRAPH_COLOR_COUNT );
			b3GraphColor* color = graph->colors + contact->colorIndex;
			b3ContactSpec* spec = b3Array_Get( color->contacts, contact->localIndex );
			spec->manifoldCount = (uint16_t)contact->manifoldCount;
		}

		// State changes that affect island connectivity. Also affects contact events.
		if ( touching == true && wasTouching == false )
		{
			contact->flags |= b3_simStartedTouching;
			b3SetBit( &taskContext->contactStateBitSet, contactIndex );
		}
		else if ( touching == false && wasTouching == true )
		{
			contact->flags |= b3_simStoppedTouching;
			b3SetBit( &taskContext->contactStateBitSet, contactIndex );
		}

		// A contact that stops touching keeps the flag, which says whether its begin was reported.
		if ( touching )
		{
			bool wasApart = ( contact->flags & b3_contactApartFlag ) != 0;
			contact->flags = apart ? contact->flags | b3_contactApartFlag : contact->flags & ~b3_contactApartFlag;
			if ( wasTouching && apart != wasApart )
			{
				contact->flags |= b3_simApartChanged;
				b3SetBit( &taskContext->contactStateBitSet, contactIndex );
			}
		}

		if ( touching )
		{
			int manifoldCount = contact->manifoldCount;
			b3Manifold* manifolds = contact->manifolds;
			for ( int manifoldIndex = 0; manifoldIndex < manifoldCount; ++manifoldIndex )
			{
				b3Manifold* manifold = manifolds + manifoldIndex;
				int pointCount = manifold->pointCount;
				for ( int pointIndex = 0; pointIndex < pointCount; ++pointIndex )
				{
					// Cache separation
					b3ManifoldPoint* mp = manifold->points + pointIndex;
					mp->baseSeparation = mp->separation;
				}
			}
		}
	}

	b3TracyCZoneEnd( collide_task );
}

static void b3AddNonTouchingContact( b3World* world, b3Contact* contact )
{
	B3_ASSERT( contact->setIndex == b3_awakeSet );
	b3SolverSet* set = b3GetSolverSet( world, b3_awakeSet );
	contact->colorIndex = B3_NULL_INDEX;
	contact->localIndex = set->contactIndices.count;
	b3Array_Push( set->contactIndices, contact->contactId );
}

static void b3RemoveNonTouchingContact( b3World* world, int setIndex, int localIndex )
{
	b3SolverSet* set = b3GetSolverSet( world, setIndex );
	int movedIndex = b3Array_RemoveSwap( set->contactIndices, localIndex );
	if ( movedIndex != B3_NULL_INDEX )
	{
		int movedContactIndex = set->contactIndices.data[localIndex];
		b3Contact* movedContact = b3Array_Get( world->contacts, movedContactIndex );
		B3_ASSERT( movedContact->setIndex == setIndex );
		B3_ASSERT( movedContact->colorIndex == B3_NULL_INDEX );
		B3_ASSERT( movedContact->localIndex == movedIndex );
		movedContact->localIndex = localIndex;
	}
}

// Rebuilds world->preCollideBodies from the body flags if a mark changed.
static void b3RefreshPreCollideBodies( b3World* world )
{
	if ( world->preCollideStale == false )
	{
		return;
	}

	b3Array_Clear( world->preCollideBodies );
	for ( int i = 0; i < world->bodies.count; ++i )
	{
		const b3Body* body = world->bodies.data + i;
		if ( body->id != B3_NULL_INDEX && ( body->flags & b3_preCollide ) )
		{
			b3Array_Push( world->preCollideBodies, i );
		}
	}
	world->preCollideStale = false;
}

// The awake contacts of the bodies marked for b3World_Collide, each once. Returns the count.
static int b3GatherPreCollideContacts( b3World* world, int* contactIndices )
{
	b3RefreshPreCollideBodies( world );

	const b3Body* bodies = world->bodies.data;
	const b3Contact* contacts = world->contacts.data;
	int count = 0;
	for ( int i = 0; i < world->preCollideBodies.count; ++i )
	{
		const b3Body* body = bodies + world->preCollideBodies.data[i];
		int contactKey = body->headContactKey;
		while ( contactKey != B3_NULL_INDEX )
		{
			int contactId = contactKey >> 1;
			int edgeIndex = contactKey & 1;
			const b3Contact* contact = contacts + contactId;
			contactKey = contact->edges[edgeIndex].nextKey;

			if ( contact->setIndex != b3_awakeSet )
			{
				continue;
			}

			// A contact between two marked bodies is taken from its first body.
			int otherId = contact->edges[edgeIndex ^ 1].bodyId;
			if ( edgeIndex == 1 && ( bodies[otherId].flags & b3_preCollide ) )
			{
				continue;
			}

			contactIndices[count] = contactId;
			count += 1;
		}
	}

	return count;
}

// b3World_EnablePreCollideSweep: pair finding makes a pair once its fat AABBs overlap, so b3World_Collide looks for the
// others that touch within its time step as their bodies move, one of them marked: it searches from the marked shapes.
// A pair of moving bodies closes by more than the speculative distance only if one of the two moves more than half of
// it away from any one shared motion (is fast: b3ChooseSweepDrift). The fast shapes go in a temporary tree by their
// bounds over the time step, which every marked shape searches. A fast marked shape also searches a temporary tree of
// the slow unmarked shapes that are not static. A marked shape that moves more than the whole distance, fast or not,
// searches the static tree.
//
// A body's shapes never pair, nor do the bodies of one sweep group (b3Body_SetSweepGroup), and there may be thousands of
// either, all next to each other: in the temporary trees each group, and each other marked body with several shapes, has
// a category bit of its own, which its searches leave out. Everything else, and those past the last free bit, share one.
#define B3_SWEEP_SHARED_BIT ( 1ull << 63 )
#define B3_SWEEP_GROUP_CAPACITY 63

typedef struct b3SweepPairs
{
	// How far each awake body moves over the time step, by awake index
	b3Vec3* moves;
	// The shared motion that fast is measured from
	b3Vec3 drift;
	int* markedShapes;
	// The category mask of each marked shape's search of the fast tree
	uint64_t* markedMasks;
	int markedCount;
	// The category bits given out, and the sweep groups that have one
	uint64_t nextBit;
	int groups[B3_SWEEP_GROUP_CAPACITY];
	uint64_t groupBits[B3_SWEEP_GROUP_CAPACITY];
	int groupCount;
	// The fast shapes' bounds over the time step
	b3DynamicTree fastTree;
	// The slow, unmarked, non-static shapes' bounds
	b3DynamicTree slowTree;
} b3SweepPairs;

// The search from one marked shape
typedef struct b3SweepQuery
{
	b3World* world;
	const b3SweepPairs* sweep;
	b3Array( uint64_t ) * pairKeys;
	int shapeId;
	bool fast;
	// The compound pair whose children are being queried
	int compoundShapeId;
	int convexShapeId;
} b3SweepQuery;

static b3Vec3 b3SweepMove( const b3SweepPairs* sweep, const b3Body* body )
{
	return body->setIndex == b3_awakeSet ? sweep->moves[body->localIndex] : b3Vec3_zero;
}

static bool b3IsSweepFast( const b3SweepPairs* sweep, b3Vec3 move )
{
	float slowest = 0.5f * B3_SPECULATIVE_DISTANCE;
	return b3DistanceSquared( move, sweep->drift ) > slowest * slowest;
}

// A static shape and a body moving by move can close by more than the speculative distance
static bool b3CanSweepIntoStatic( b3Vec3 move )
{
	return b3LengthSquared( move ) > B3_SPECULATIVE_DISTANCE * B3_SPECULATIVE_DISTANCE;
}

// Half a step of gravity, shortened to under half the speculative distance, leaves neither a resting body, which gravity
// alone would move the whole of it, nor a static or sleeping one fast. Where bodies move together, as the pieces of a
// falling object do, their mean motion leaves far fewer of them fast. It is taken only while it does, and while every
// body that is not moving is out of the account: a static one is searched for apart (b3CanSweepIntoStatic), but not a
// sleeping one, nor one the marked bodies' static shapes need found.
static b3Vec3 b3ChooseSweepDrift( b3World* world, b3SweepPairs* sweep, int moveCount, float timeStep )
{
	b3Vec3 halfFall = b3MulSV( 0.5f * timeStep * timeStep, world->gravity );
	float longest = 0.49f * B3_SPECULATIVE_DISTANCE;
	float length = b3Length( halfFall );
	b3Vec3 rest = length > longest ? b3MulSV( longest / length, halfFall ) : halfFall;

	for ( int i = 0; i < world->sleepingSets.count; ++i )
	{
		if ( world->sleepingSets.data[i].bodySims.count > 0 )
		{
			return rest;
		}
	}

	for ( int i = 0; i < world->preCollideBodies.count; ++i )
	{
		if ( world->bodies.data[world->preCollideBodies.data[i]].type == b3_staticBody )
		{
			return rest;
		}
	}

	b3Vec3 sum = b3Vec3_zero;
	for ( int i = 0; i < moveCount; ++i )
	{
		sum = b3Add( sum, sweep->moves[i] );
	}
	b3Vec3 mean = b3MulSV( 1.0f / (float)moveCount, sum );

	int restFast = 0;
	int meanFast = 0;
	for ( int i = 0; i < moveCount; ++i )
	{
		sweep->drift = rest;
		restFast += b3IsSweepFast( sweep, sweep->moves[i] ) ? 1 : 0;
		sweep->drift = mean;
		meanFast += b3IsSweepFast( sweep, sweep->moves[i] ) ? 1 : 0;
	}

	return meanFast < restFast ? mean : rest;
}

// The next category bit, or the shared one when they have run out
static uint64_t b3TakeSweepBit( b3SweepPairs* sweep )
{
	uint64_t bit = sweep->nextBit;
	if ( bit != B3_SWEEP_SHARED_BIT )
	{
		sweep->nextBit <<= 1;
	}
	return bit;
}

// A sweep group's category bit. A group without one is given one if add is set.
static uint64_t b3SweepGroupBit( b3SweepPairs* sweep, int group, bool add )
{
	for ( int i = 0; i < sweep->groupCount; ++i )
	{
		if ( sweep->groups[i] == group )
		{
			return sweep->groupBits[i];
		}
	}

	uint64_t bit = add ? b3TakeSweepBit( sweep ) : B3_SWEEP_SHARED_BIT;
	if ( bit != B3_SWEEP_SHARED_BIT )
	{
		sweep->groups[sweep->groupCount] = group;
		sweep->groupBits[sweep->groupCount] = bit;
		sweep->groupCount += 1;
	}
	return bit;
}

// The sweep group most marked bodies are in, if one has more than half of them (Boyer-Moore), else any or zero
static int b3MainSweepGroup( const b3World* world )
{
	int group = 0;
	int lead = 0;
	for ( int i = 0; i < world->preCollideBodies.count; ++i )
	{
		int other = world->bodies.data[world->preCollideBodies.data[i]].sweepGroup;
		if ( lead == 0 )
		{
			group = other;
			lead = 1;
		}
		else
		{
			lead += other == group ? 1 : -1;
		}
	}
	return group;
}

static b3AABB b3SweptBounds( b3AABB aabb, b3Vec3 move )
{
	b3AABB moved = { b3Add( aabb.lowerBound, move ), b3Add( aabb.upperBound, move ) };
	return b3AABB_Union( aabb, moved );
}

// Narrows [*first, *last] to the times t at which t * d is in [lower, upper]. False if none is left.
static bool b3ClipSweepTimes( float lower, float upper, float d, float* first, float* last )
{
	if ( d == 0.0f )
	{
		return lower <= 0.0f && 0.0f <= upper;
	}

	float t1 = lower / d;
	float t2 = upper / d;
	*first = b3MaxFloat( *first, b3MinFloat( t1, t2 ) );
	*last = b3MinFloat( *last, b3MaxFloat( t1, t2 ) );
	return *first <= *last;
}

// Does b, moving by d relative to a, come within the speculative distance of it?
static bool b3SweptOverlap( b3AABB a, b3AABB b, b3Vec3 d )
{
	b3AABB box = b3AABB_Inflate( a, B3_SPECULATIVE_DISTANCE );
	b3Vec3 lower = b3Sub( box.lowerBound, b.upperBound );
	b3Vec3 upper = b3Sub( box.upperBound, b.lowerBound );
	float first = 0.0f;
	float last = 1.0f;
	return b3ClipSweepTimes( lower.x, upper.x, d.x, &first, &last ) &&
		   b3ClipSweepTimes( lower.y, upper.y, d.y, &first, &last ) &&
		   b3ClipSweepTimes( lower.z, upper.z, d.z, &first, &last );
}

// Records the pair if its contact would be a swept one (b3SweepContactShift). childIndex is the compound's child when
// one of the two is a compound, else zero.
static void b3TestSweepPair( b3SweepQuery* query, int shapeId1, int shapeId2, int childIndex )
{
	b3World* world = query->world;
	int lowId = b3MinInt( shapeId1, shapeId2 );
	int highId = b3MaxInt( shapeId1, shapeId2 );
	b3Shape* shapeA = world->shapes.data + lowId;
	b3Shape* shapeB = world->shapes.data + highId;

	// A mesh, height field or compound is A, as in the contact.
	if ( shapeB->type != b3_sphereShape && shapeB->type != b3_capsuleShape && shapeB->type != b3_hullShape )
	{
		b3Shape* swap = shapeA;
		shapeA = shapeB;
		shapeB = swap;
	}

	uint64_t key = b3ShapePairKey( lowId, highId, childIndex );
	if ( b3ContainsKey( &world->broadPhase.pairSet, key ) )
	{
		return;
	}

	b3Body* bodyA = world->bodies.data + shapeA->bodyId;
	b3Body* bodyB = world->bodies.data + shapeB->bodyId;
	const b3BodyState* awakeStates = b3GetSolverSet( world, b3_awakeSet )->bodyStates.data;
	int encodedA = bodyA->setIndex == b3_awakeSet ? bodyA->localIndex : B3_NULL_INDEX;
	int encodedB = bodyB->setIndex == b3_awakeSet ? bodyB->localIndex : B3_NULL_INDEX;
	b3Vec3 shift, motion;
	if ( b3SweepContactShift( world, awakeStates, shapeA, b3GetBodySim( world, bodyA ), encodedA, shapeB,
							  b3GetBodySim( world, bodyB ), encodedB, childIndex, world->preCollideTime, &shift,
							  &motion ) &&
		 b3ShouldCreatePair( world, lowId, highId ) )
	{
		b3Array_Push( *query->pairKeys, key );
	}
}

static bool b3SweepChildCallback( int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );
	b3SweepQuery* query = (b3SweepQuery*)context;
	b3TestSweepPair( query, query->compoundShapeId, query->convexShapeId, (int)userData );
	return true;
}

// The searching shape and another that a tree query found: the cheap tests, then the sweep itself
static void b3ConsiderSweepPair( b3SweepQuery* query, int otherShapeId )
{
	b3World* world = query->world;
	const b3Shape* shape = world->shapes.data + query->shapeId;
	const b3Shape* other = world->shapes.data + otherShapeId;
	const b3Body* body = world->bodies.data + shape->bodyId;
	const b3Body* otherBody = world->bodies.data + other->bodyId;
	if ( body->sweepGroup != 0 && body->sweepGroup == otherBody->sweepGroup )
	{
		return;
	}

	b3Vec3 move = b3SweepMove( query->sweep, body );
	b3Vec3 otherMove = b3SweepMove( query->sweep, otherBody );

	if ( shape->type == b3_compoundShape || other->type == b3_compoundShape )
	{
		bool isCompound = shape->type == b3_compoundShape;
		const b3Shape* compound = isCompound ? shape : other;
		const b3Shape* convex = isCompound ? other : shape;
		b3AABB bounds = b3SweptBounds( convex->aabb, isCompound ? otherMove : move );
		b3Transform transform = b3ToRelativeTransform( b3GetBodyTransform( world, compound->bodyId ), b3Pos_zero );
		bounds = b3AABB_Transform( b3InvertTransform( transform ), b3AABB_Inflate( bounds, B3_SPECULATIVE_DISTANCE ) );
		b3TreeView view = b3GetCompoundTreeView( compound->compound );
		query->compoundShapeId = compound->id;
		query->convexShapeId = convex->id;
		b3TreeView_Query( &view, bounds, B3_DEFAULT_MASK_BITS, false, b3SweepChildCallback, query );
		return;
	}

	// Pair finding made the pairs whose fat AABBs overlap
	if ( b3AABB_Overlaps( world->fatAABBs.data[query->shapeId], world->fatAABBs.data[otherShapeId] ) == false &&
		 b3SweptOverlap( shape->aabb, other->aabb, b3Sub( otherMove, move ) ) )
	{
		b3TestSweepPair( query, query->shapeId, otherShapeId, 0 );
	}
}

// For the static tree and the tree of slow shapes
static bool b3SweepSlowCallback( int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );
	b3SweepQuery* query = (b3SweepQuery*)context;
	b3World* world = query->world;
	int otherShapeId = (int)userData;
	const b3Shape* other = world->shapes.data + otherShapeId;

	// A slow marked one finds this shape in the tree of fast shapes.
	if ( ( world->bodies.data[other->bodyId].flags & b3_preCollide ) == 0 )
	{
		b3ConsiderSweepPair( query, otherShapeId );
	}

	return true;
}

// For the tree of fast shapes
static bool b3SweepFastCallback( int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );
	b3SweepQuery* query = (b3SweepQuery*)context;
	b3World* world = query->world;
	int otherShapeId = (int)userData;
	const b3Shape* other = world->shapes.data + otherShapeId;

	// Two fast marked shapes find each other: the pair is taken once.
	if ( other->bodyId == world->shapes.data[query->shapeId].bodyId ||
		 ( query->fast && otherShapeId < query->shapeId &&
		   ( world->bodies.data[other->bodyId].flags & b3_preCollide ) ) )
	{
		return true;
	}

	b3ConsiderSweepPair( query, otherShapeId );
	return true;
}

// Stops at the first static shape that is not a marked body's.
static bool b3SweepAnyStaticCallback( int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );
	b3SweepQuery* query = (b3SweepQuery*)context;
	const b3Shape* shape = query->world->shapes.data + (int)userData;
	if ( query->world->bodies.data[shape->bodyId].flags & b3_preCollide )
	{
		return true;
	}

	query->shapeId = shape->id;
	return false;
}

static void b3SweepPairsTask( int startIndex, int endIndex, int workerIndex, void* context )
{
	b3World* world = (b3World*)context;
	const b3SweepPairs* sweep = world->stepContext->sweepPairs;
	for ( int i = startIndex; i < endIndex; ++i )
	{
		int shapeId = sweep->markedShapes[i];
		const b3Shape* shape = world->shapes.data + shapeId;
		b3Vec3 move = b3SweepMove( sweep, world->bodies.data + shape->bodyId );
		b3AABB bounds = b3AABB_Inflate( b3SweptBounds( shape->aabb, move ), B3_SPECULATIVE_DISTANCE );

		b3SweepQuery query = {
			.world = world,
			.sweep = sweep,
			.pairKeys = &world->taskContexts.data[workerIndex].pairKeys,
			.shapeId = shapeId,
			.fast = b3IsSweepFast( sweep, move ),
		};

		if ( b3CanSweepIntoStatic( move ) )
		{
			b3DynamicTree_Query( world->broadPhase.trees + b3_staticBody, bounds, B3_DEFAULT_MASK_BITS, false,
								 b3SweepSlowCallback, &query );
		}
		if ( query.fast )
		{
			b3DynamicTree_Query( &sweep->slowTree, bounds, sweep->markedMasks[i], false, b3SweepSlowCallback, &query );
		}
		b3DynamicTree_Query( &sweep->fastTree, bounds, sweep->markedMasks[i], false, b3SweepFastCallback, &query );
	}
}

// Stages the search of b3World_Collide for the pairs about to meet. b3EndSweepPairs makes their contacts.
static void b3BeginSweepPairs( b3StepContext* context )
{
	b3World* world = context->world;
	float timeStep = world->preCollideTime;
	if ( context->collideOnly == false || world->preCollideSweep == false || ( timeStep > 0.0f ) == false )
	{
		return;
	}

	b3RefreshPreCollideBodies( world );
	const b3SolverSet* awakeSet = b3GetSolverSet( world, b3_awakeSet );
	int moveCount = awakeSet->bodySims.count;
	int shapeCount = world->shapes.count;
	if ( world->preCollideBodies.count == 0 || moveCount == 0 || shapeCount == 0 )
	{
		return;
	}

	b3Stack* alloc = &world->stack;
	b3SweepPairs* sweep = (b3SweepPairs*)b3StackAlloc( alloc, sizeof( b3SweepPairs ), "sweep pairs" );
	sweep->moves = (b3Vec3*)b3StackAlloc( alloc, moveCount * sizeof( b3Vec3 ), "sweep moves" );
	sweep->markedShapes = (int*)b3StackAlloc( alloc, shapeCount * sizeof( int ), "sweep marked shapes" );
	sweep->markedMasks = (uint64_t*)b3StackAlloc( alloc, shapeCount * sizeof( uint64_t ), "sweep marked masks" );
	sweep->markedCount = 0;
	// Small, as most frames put little or nothing in them
	sweep->fastTree = b3DynamicTree_Create( 16 );
	sweep->slowTree = b3DynamicTree_Create( 16 );

	for ( int i = 0; i < moveCount; ++i )
	{
		const b3BodySim* sim = awakeSet->bodySims.data + i;
		b3Vec3 velocity = b3SweepVelocity( world, awakeSet->bodyStates.data, sim, i, timeStep );
		sweep->moves[i] = b3MulSV( timeStep, velocity );
	}
	sweep->drift = b3ChooseSweepDrift( world, sweep, moveCount, timeStep );

	b3PendingLeaves fastLeaves = { 0 };
	b3PendingLeaves slowLeaves = { 0 };
	int fastCount = 0;
	bool markedFast = false;
	bool markedMoving = false;
	// The marked bodies with shapes, and the reach of all those shapes over the time step
	int markedBodies = 0;
	b3AABB reach = { 0 };
	sweep->nextBit = 1;
	sweep->groupCount = 0;
	// The largest group is where a bit saves the most, so it gets one before the others can run out.
	int mainGroup = b3MainSweepGroup( world );
	if ( mainGroup != 0 )
	{
		b3SweepGroupBit( sweep, mainGroup, true );
	}
	for ( int i = 0; i < world->preCollideBodies.count; ++i )
	{
		const b3Body* body = world->bodies.data + world->preCollideBodies.data[i];
		uint64_t bit = B3_SWEEP_SHARED_BIT;
		if ( body->sweepGroup != 0 )
		{
			bit = b3SweepGroupBit( sweep, body->sweepGroup, true );
		}
		else if ( body->shapeCount > 1 )
		{
			bit = b3TakeSweepBit( sweep );
		}
		uint64_t mask = bit == B3_SWEEP_SHARED_BIT ? B3_DEFAULT_MASK_BITS : ~bit;

		b3Vec3 move = b3SweepMove( sweep, body );
		bool fast = b3IsSweepFast( sweep, move );
		int before = sweep->markedCount;
		int shapeId = body->headShapeId;
		while ( shapeId != B3_NULL_INDEX )
		{
			const b3Shape* shape = world->shapes.data + shapeId;
			if ( shape->proxyKey != B3_NULL_INDEX && shape->sensorIndex == B3_NULL_INDEX )
			{
				b3AABB swept = b3SweptBounds( shape->aabb, move );
				reach = sweep->markedCount == 0 ? swept : b3AABB_Union( reach, swept );
				sweep->markedShapes[sweep->markedCount] = shapeId;
				sweep->markedMasks[sweep->markedCount] = mask;
				sweep->markedCount += 1;
				if ( fast )
				{
					b3DynamicTree_CreateDeferredProxy( &sweep->fastTree, b3SweptBounds( shape->aabb, move ), bit,
													   (uint64_t)shapeId, false, &fastLeaves );
					fastCount += 1;
					markedFast = true;
				}
			}
			shapeId = shape->nextShapeId;
		}
		if ( sweep->markedCount > before )
		{
			markedBodies += 1;
			markedMoving = markedMoving || b3CanSweepIntoStatic( move );
		}
	}
	int markedFastCount = fastCount;

	// The unmarked shapes: the fast ones always, the slow ones only for a fast marked shape to find.
	for ( int shapeId = 0; shapeId < shapeCount && sweep->markedCount > 0; ++shapeId )
	{
		const b3Shape* shape = world->shapes.data + shapeId;
		if ( shape->id != shapeId || shape->proxyKey == B3_NULL_INDEX || shape->sensorIndex != B3_NULL_INDEX ||
			 B3_PROXY_TYPE( shape->proxyKey ) == b3_staticBody )
		{
			continue;
		}

		const b3Body* body = world->bodies.data + shape->bodyId;
		if ( body->flags & b3_preCollide )
		{
			continue;
		}

		b3Vec3 move = b3SweepMove( sweep, body );
		bool fast = b3IsSweepFast( sweep, move );
		uint64_t bit = body->sweepGroup != 0 ? b3SweepGroupBit( sweep, body->sweepGroup, false ) : B3_SWEEP_SHARED_BIT;
		if ( fast )
		{
			b3DynamicTree_CreateDeferredProxy( &sweep->fastTree, b3SweptBounds( shape->aabb, move ), bit,
											   (uint64_t)shapeId, false, &fastLeaves );
			fastCount += 1;
		}
		else if ( markedFast )
		{
			b3DynamicTree_CreateDeferredProxy( &sweep->slowTree, b3SweptBounds( shape->aabb, move ), bit,
											   (uint64_t)shapeId, false, &slowLeaves );
		}
	}
	// A lone marked body with no other shapes but static ones has no partner among its own: nothing needs the fast
	// tree, and with no static shape within reach there is nothing to find.
	if ( markedBodies == 1 && fastCount == markedFastCount && slowLeaves.count == 0 && fastCount > 0 )
	{
		fastLeaves.count = 0;
		b3SweepQuery query = { .world = world, .shapeId = B3_NULL_INDEX };
		b3DynamicTree_Query( world->broadPhase.trees + b3_staticBody, b3AABB_Inflate( reach, B3_SPECULATIVE_DISTANCE ),
							 B3_DEFAULT_MASK_BITS, false, b3SweepAnyStaticCallback, &query );
		if ( query.shapeId == B3_NULL_INDEX )
		{
			fastCount = 0;
			markedMoving = false;
		}
	}
	b3DynamicTree_InsertPending( &sweep->fastTree, &fastLeaves );
	b3DynamicTree_InsertPending( &sweep->slowTree, &slowLeaves );

	// With nothing fast and no marked body moving there is no pair to find.
	if ( fastCount == 0 && markedMoving == false )
	{
		sweep->markedCount = 0;
	}

	for ( int i = 0; i < world->workerCount; ++i )
	{
		b3Array_Clear( world->taskContexts.data[i].pairKeys );
	}

	context->sweepPairs = sweep;
	b3StageParallelFor( world, b3_taskPairs, b3SweepPairsTask, sweep->markedCount, 16, world );
}

static void b3EndSweepPairs( b3StepContext* context )
{
	b3SweepPairs* sweep = context->sweepPairs;
	if ( sweep == NULL )
	{
		return;
	}

	b3World* world = context->world;
	b3CreatePairContacts( world );

	b3DynamicTree_Destroy( &sweep->fastTree );
	b3DynamicTree_Destroy( &sweep->slowTree );
	b3Stack* alloc = &world->stack;
	b3StackFree( alloc, sweep->markedMasks );
	b3StackFree( alloc, sweep->markedShapes );
	b3StackFree( alloc, sweep->moves );
	b3StackFree( alloc, sweep );
	context->sweepPairs = NULL;
}

// Narrow-phase collision
static void b3BeginCollide( b3StepContext* context )
{
	b3World* world = context->world;

	B3_ASSERT( world->workerCount > 0 );

	// Gather contacts from all the graph colors into a single array for easier parallel-for
	int touchingCount = 0;

	b3GraphColor* graphColors = world->constraintGraph.colors;
	for ( int i = 0; i < B3_GRAPH_COLOR_COUNT; ++i )
	{
		touchingCount += graphColors[i].convexContacts.count + graphColors[i].contacts.count;
	}

	b3SolverSet* awakeSet = b3GetSolverSet( world, b3_awakeSet );
	int nonTouchingCount = awakeSet->contactIndices.count;

	int contactCount = touchingCount + nonTouchingCount;
	context->collideContactCount = contactCount;

	if ( contactCount == 0 )
	{
		return;
	}

	b3TracyCZoneNC( collide, "Narrow Phase Setup", b3_colorDarkOrchid, true );

	int* contactIndices = (int*)b3StackAlloc( &world->stack, contactCount * sizeof( int ), "contact indices" );

	if ( context->collideOnly )
	{
		contactCount = b3GatherPreCollideContacts( world, contactIndices );
		context->collideContactCount = contactCount;
		if ( contactCount == 0 )
		{
			b3StackFree( &world->stack, contactIndices );
			b3TracyCZoneEnd( collide );
			return;
		}

		touchingCount = contactCount;
		nonTouchingCount = 0;
	}

	int contactIndex = context->collideOnly ? contactCount : 0;
	for ( int i = 0; i < B3_GRAPH_COLOR_COUNT && context->collideOnly == false; ++i )
	{
		b3GraphColor* color = graphColors + i;
		int count = color->convexContacts.count;
		for ( int j = 0; j < count; ++j )
		{
			contactIndices[contactIndex] = color->convexContacts.data[j];
			contactIndex += 1;
		}

		count = color->contacts.count;
		for ( int j = 0; j < count; ++j )
		{
			contactIndices[contactIndex] = color->contacts.data[j].contactId;
			contactIndex += 1;
		}
	}

	B3_ASSERT( contactIndex == touchingCount );

	if ( nonTouchingCount > 0 && context->collideOnly == false )
	{
		int* nonTouchingIndices = awakeSet->contactIndices.data;
		memcpy( contactIndices + touchingCount, nonTouchingIndices, nonTouchingCount * sizeof( int ) );
	}

	context->awakeContactIndices = contactIndices;

	// Contact bit set on ids because contact pointers are unstable as they move between touching and not touching.
	int contactIdCapacity = b3GetIdCapacity( &world->contactIdPool );
	for ( int i = 0; i < world->workerCount; ++i )
	{
		b3TaskContext* taskContext = world->taskContexts.data + i;
		b3SetBitCountAndClear( &taskContext->contactStateBitSet, contactIdCapacity );
		taskContext->satCallCount = 0;
		taskContext->satCacheHitCount = 0;
		taskContext->recycledContactCount = 0;
		memset( taskContext->manifoldCounts, 0, sizeof( taskContext->manifoldCounts ) );
	}

	// Task should take at least 40us on a 4GHz CPU (10K cycles)
	int minRange = 20;
	b3StageParallelFor( world, b3_taskCollide, b3CollideTask, contactCount, minRange, context );

	b3TracyCZoneEnd( collide );
}

static void b3EndCollide( b3StepContext* context )
{
	b3World* world = context->world;

	if ( context->collideContactCount == 0 )
	{
		return;
	}

	b3StackFree( &world->stack, context->awakeContactIndices );
	context->awakeContactIndices = NULL;

	// Serially update contact state
	// todo bring this zone together with island merge
	b3TracyCZoneNC( contact_state, "Contact State", b3_colorLightSlateGray, true );

	int satMultiplier = context->dt > 0.0f ? 1 : 0;

	// Bitwise OR all contact bits
	b3BitSet* bitSet = &world->taskContexts.data[0].contactStateBitSet;
	world->satCallCount = satMultiplier * world->taskContexts.data[0].satCallCount;
	world->satCacheHitCount = satMultiplier * world->taskContexts.data[0].satCacheHitCount;
	memcpy( world->manifoldCounts, world->taskContexts.data[0].manifoldCounts, B3_MAX_MANIFOLDS * sizeof( int ) );

	for ( int i = 1; i < world->workerCount; ++i )
	{
		b3InPlaceUnion( bitSet, &world->taskContexts.data[i].contactStateBitSet );
		world->satCallCount += world->taskContexts.data[i].satCallCount;
		world->satCacheHitCount += world->taskContexts.data[i].satCacheHitCount;
		for ( int j = 0; j < B3_MAX_MANIFOLDS; ++j )
		{
			world->manifoldCounts[j] += world->taskContexts.data[i].manifoldCounts[j];
		}
	}

	// Release per-step overflow blocks and grow the backing capacity if last
	// step's demand exceeded it. Contact processing is the only consumer of
	// these arenas and is finished by this point.
	for ( int i = 0; i < world->workerCount; ++i )
	{
		b3ArenaSync( &world->taskContexts.data[i].arena );
	}

	int endEventArrayIndex = world->endEventArrayIndex;

	const b3Shape* shapes = world->shapes.data;
	uint16_t worldId = world->worldId;

	// Process contact state changes. Iterate over set bits
	for ( uint32_t k = 0; k < bitSet->blockCount; ++k )
	{
		uint64_t bits = bitSet->bits[k];
		while ( bits != 0 )
		{
			uint32_t ctz = b3CTZ64( bits );
			int contactId = (int)( 64 * k + ctz );

			b3Contact* contact = b3Array_Get( world->contacts, contactId );
			B3_ASSERT( contact->setIndex == b3_awakeSet );

			const b3Shape* shapeA = shapes + contact->shapeIdA;
			const b3Shape* shapeB = shapes + contact->shapeIdB;
			b3ShapeId shapeIdA = { shapeA->id + 1, worldId, shapeA->generation };
			b3ShapeId shapeIdB = { shapeB->id + 1, worldId, shapeB->generation };
			b3ContactId contactFullId = {
				.index1 = contactId + 1,
				.world0 = worldId,
				.padding = 0,
				.generation = contact->generation,
			};
			uint32_t flags = contact->flags;

			if ( flags & b3_simDisjoint )
			{
				// Bounding boxes no longer overlap
				b3DestroyContact( world, contact, false );
				contact = NULL;
			}
			else if ( flags & b3_simStartedTouching )
			{
				B3_ASSERT( contact->islandId == B3_NULL_INDEX );

				if ( ( flags & b3_contactEnableContactEvents ) != 0 && ( flags & b3_contactApartFlag ) == 0 )
				{
					b3ContactBeginTouchEvent event = { shapeIdA, shapeIdB, contactFullId };
					b3Array_Push( world->contactBeginEvents, event );
				}

				B3_ASSERT( contact->manifoldCount > 0 );
				B3_ASSERT( contact->setIndex == b3_awakeSet );

				// Link first because this wakes colliding bodies and ensures the body sims
				// are in the correct place.
				contact->flags &= ~b3_simStartedTouching;
				contact->flags |= b3_contactTouchingFlag;
				b3LinkContact( world, contact );

				// Make sure these didn't change
				B3_ASSERT( contact->colorIndex == B3_NULL_INDEX );

				// Contact sim pointer may have become orphaned due to awake set growth,
				// so I just need to refresh it.

				int oldLocalIndex = contact->localIndex;

				b3AddContactToGraph( world, contact );
				b3RemoveNonTouchingContact( world, b3_awakeSet, oldLocalIndex );
			}
			else if ( flags & b3_simStoppedTouching )
			{
				contact->flags &= ~b3_simStoppedTouching;
				contact->flags &= ~b3_contactTouchingFlag;

				bool wasReported = ( contact->flags & b3_contactApartFlag ) == 0;
				contact->flags &= ~b3_contactApartFlag;
				if ( ( contact->flags & b3_contactEnableContactEvents ) != 0 && wasReported )
				{
					b3ContactEndTouchEvent event = { shapeIdA, shapeIdB, contactFullId };
					b3Array_Push( world->contactEndEvents[endEventArrayIndex], event );
				}

				B3_ASSERT( contact->manifoldCount == 0 );

				// Cache these here for the remove below
				int colorIndex = contact->colorIndex;
				int localIndex = contact->localIndex;

				b3UnlinkContact( world, contact );
				int bodyIdA = contact->edges[0].bodyId;
				int bodyIdB = contact->edges[1].bodyId;

				b3AddNonTouchingContact( world, contact );

				bool isMeshContact = contact->flags & b3_simMeshContact;
				b3RemoveContactFromGraph( world, bodyIdA, bodyIdB, colorIndex, localIndex, isMeshContact );
				contact = NULL;
			}
			else if ( flags & b3_simApartChanged )
			{
				contact->flags &= ~b3_simApartChanged;

				// Still touching: the shapes met, or only the sweep holds them again
				if ( ( flags & b3_contactEnableContactEvents ) != 0 )
				{
					if ( flags & b3_contactApartFlag )
					{
						b3ContactEndTouchEvent event = { shapeIdA, shapeIdB, contactFullId };
						b3Array_Push( world->contactEndEvents[endEventArrayIndex], event );
					}
					else
					{
						b3ContactBeginTouchEvent event = { shapeIdA, shapeIdB, contactFullId };
						b3Array_Push( world->contactBeginEvents, event );
					}
				}
			}

			// Clear the smallest set bit
			bits = bits & ( bits - 1 );
		}
	}

	b3ValidateSolverSets( world );
	b3ValidateContacts( world );

	b3TracyCZoneEnd( contact_state );
}

static void b3PrepareStepContext( b3World* world, b3StepContext* context )
{
	float timeStep = context->dt;
	context->subStepCount = b3MaxInt( 1, context->subStepCount );

	if ( timeStep > 0.0f )
	{
		context->inv_dt = 1.0f / timeStep;
		context->h = timeStep / context->subStepCount;
		context->inv_h = context->subStepCount * context->inv_dt;
	}
	else
	{
		context->inv_dt = 0.0f;
		context->h = 0.0f;
		context->inv_h = 0.0f;
	}

	world->inv_h = context->inv_h;
	world->inv_dt = context->inv_dt;

	// Hertz values get reduced for large time steps
	float contactHertz = b3MinFloat( world->contactHertz, 0.125f * context->inv_h );
	context->contactSoftness = b3MakeSoft( contactHertz, world->contactDampingRatio, context->h );
	context->staticSoftness = b3MakeSoft( 2.0f * contactHertz, 0.5f * world->contactDampingRatio, context->h );

	context->maxLinearVelocity = world->maxLinearSpeed;
	context->enableWarmStarting = world->enableWarmStarting;
}

static b3TaskBatch b3MakeTaskBatch( b3StepContext* context )
{
	int deferredCount = context->batchTaskBase == 0 && context->tasks[0].deferred ? 1 : 0;
	b3AtomicStoreInt( &context->pendingCount, context->batchTaskCount - deferredCount );

	return (b3TaskBatch){
		.tasks = context->tasks + context->batchTaskBase,
		.count = context->batchTaskCount,
		.joinTasks = context->joinTree ? context->tasks : NULL,
		.joinCount = context->joinTree ? 1 : 0,
	};
}

static void b3LaunchTreeTask( b3StepContext* context, bool deferred )
{
	B3_ASSERT( context->treeStaged && context->treeLaunched == false );
	context->batchTaskBase = 0;
	context->batchTaskCount += 1;
	context->treeLaunched = true;

	if ( deferred == false )
	{
		context->tasks[0].deferred = false;
		b3AtomicStoreInt( &context->treePending, 0 );
	}
}

static void b3JoinTreeTask( b3StepContext* context )
{
	if ( context->treeStaged )
	{
		B3_ASSERT( b3AtomicLoadInt( &context->treePending ) == 0 );
		context->treeStaged = false;
		b3ValidateNoMoved( &context->world->broadPhase );
	}
}

static void b3EnterSensors( b3World* world, b3StepContext* context )
{
	context->phase = b3_stepSensors;
	context->sensorTicks = b3GetTicks();
	b3BeginSensors( world );
}

static void b3EndStep( b3World* world )
{
	b3StepContext* context = world->stepContext;
	B3_ASSERT( context->treeStaged == false );

	world->profile.step = b3GetMilliseconds( context->stepTicks );

	B3_ASSERT( world->stack.allocation == 0 );

	// Ensure stack is large enough
	b3GrowStack( &world->stack );

	// Swap end event array buffers
	world->endEventArrayIndex = 1 - world->endEventArrayIndex;
	b3Array_Clear( world->sensorEndEvents[world->endEventArrayIndex] );
	b3Array_Clear( world->contactEndEvents[world->endEventArrayIndex] );

	if ( world->recording != NULL )
	{
		b3WorldId worldId = { (uint16_t)( world->worldId + 1 ), world->generation };
		uint64_t hash = b3HashWorldState( world );
		b3RecArgs_StateHash stateHash = { worldId, hash };
		b3RecWrite_StateHash( world->recording, &stateHash );

		// Fold this step's world bounds into the recording so a viewer can frame the whole motion.
		b3AABB worldBounds = { 0 };
		bool haveBounds = false;
		for ( int i = 0; i < b3_bodyTypeCount; ++i )
		{
			b3DynamicTree* tree = world->broadPhase.trees + i;
			if ( b3DynamicTree_GetProxyCount( tree ) == 0 )
			{
				continue;
			}
			b3AABB bounds = b3DynamicTree_GetRootBounds( tree );
			worldBounds = haveBounds ? b3AABB_Union( worldBounds, bounds ) : bounds;
			haveBounds = true;
		}
		if ( haveBounds )
		{
			b3RecAccumulateBounds( world->recording, worldBounds );
		}
	}

	context->phase = b3_stepIdle;
	world->locked = false;

	b3TracyCFrame;
}

// The end of b3World_Collide. The step that follows reports the contact begin events made here.
static void b3EndCollideOnly( b3World* world )
{
	b3StepContext* context = world->stepContext;
	B3_ASSERT( context->treeStaged == false );
	B3_ASSERT( world->stack.allocation == 0 );

	b3GrowStack( &world->stack );

	world->keepBeginEvents = true;
	context->phase = b3_stepIdle;
	world->locked = false;
}

static b3TaskBatch b3AdvanceStep( b3World* world )
{
	b3StepContext* context = world->stepContext;

	for ( ;; )
	{
		b3ResetTaskBatch( context );

		switch ( context->phase )
		{
			case b3_stepBegin:
				context->phase = b3_stepCrossPairs;
				context->pairTicks = b3GetTicks();
				context->pairsUpdated = b3BeginPairs( world );
				break;

			case b3_stepCrossPairs:
				context->phase = b3_stepSelfPairs;
				if ( context->pairsUpdated )
				{
					b3StageSelfPairs( world );
				}
				break;

			case b3_stepSelfPairs:
				if ( context->pairsUpdated )
				{
					b3EndPairs( world );
				}

				context->phase = b3_stepSweepPairs;
				b3BeginSweepPairs( context );
				break;

			case b3_stepSweepPairs:
				b3EndSweepPairs( context );
				world->profile.pairs = b3GetMilliseconds( context->pairTicks );

				context->phase = b3_stepCollide;
				context->collideTicks = b3GetTicks();
				if ( context->collideOnly )
				{
					// No solve follows, so recycled manifolds are updated in the narrow phase.
					context->solveSkipped = true;
				}
				else
				{
					b3PrepareStepContext( world, context );
					context->solveSkipped =
						( context->dt > 0.0f ) == false || b3GetSolverSet( world, b3_awakeSet )->bodySims.count == 0;
				}

				b3BeginCollide( context );

				if ( context->treeStaged && ( context->batchTaskCount > 0 || context->solveSkipped ) )
				{
					b3LaunchTreeTask( context, context->solveSkipped == false );
				}
				break;

			case b3_stepCollide:
				b3EndCollide( context );
				world->profile.collide = b3GetMilliseconds( context->collideTicks );

				if ( context->collideOnly )
				{
					b3JoinTreeTask( context );
					b3EndCollideOnly( world );
					return (b3TaskBatch){ 0 };
				}

				// Integrate velocities, solve velocity constraints, and integrate positions.
				if ( context->dt > 0.0f )
				{
					context->phase = b3_stepSolve;
					context->solveTicks = b3GetTicks();
					if ( b3BeginSolve( world, context ) )
					{
						B3_ASSERT( context->solveSkipped == false );
						if ( context->treeStaged )
						{
							if ( context->treeLaunched )
							{
								context->joinTree = true;
							}
							else
							{
								b3LaunchTreeTask( context, false );
							}
						}
						break;
					}

					world->profile.solve = b3GetMilliseconds( context->solveTicks );
				}

				B3_ASSERT( context->solveSkipped );
				b3JoinTreeTask( context );
				b3EnterSensors( world, context );
				break;

			case b3_stepSolve:
				b3JoinTreeTask( context );
				context->phase = b3_stepFinalize;
				b3BeginFinalize( world, context );
				break;

			case b3_stepFinalize:
				context->phase = b3_stepBullets;
				b3BeginBullets( world, context );
				break;

			case b3_stepBullets:
				b3EndBullets( world, context );
				world->profile.solve = b3GetMilliseconds( context->solveTicks );
				b3EnterSensors( world, context );
				break;

			case b3_stepSensors:
				b3EndSensors( world );
				world->profile.sensors = b3GetMilliseconds( context->sensorTicks );
				b3EndStep( world );
				return (b3TaskBatch){ 0 };

			default:
				B3_ASSERT( false );
				return (b3TaskBatch){ 0 };
		}

		if ( context->batchTaskCount > 0 )
		{
			return b3MakeTaskBatch( context );
		}
	}
}

static b3TaskBatch b3StartStep( b3World* world, b3WorldId worldId, float timeStep, int subStepCount,
								bool signalSemaphores, bool collideOnly )
{
	// Record step inputs before simulation runs
	if ( collideOnly )
	{
		B3_REC( world, WorldCollide, worldId, timeStep );
	}
	else
	{
		B3_REC( world, Step, worldId, timeStep, subStepCount );
	}

	// Clear debug buffers
	for ( int i = 0; i < world->workerCount; ++i )
	{
		world->taskContexts.data[i].pointCount = 0;
		world->taskContexts.data[i].lineCount = 0;
	}

	// Prepare to capture events
	// Ensure user does not access stale data if there is an early return
	// The begin events of a b3World_Collide since the last step belong to this step.
	if ( world->keepBeginEvents == false )
	{
		b3Array_Clear( world->contactBeginEvents );
	}

	if ( collideOnly == false )
	{
		world->keepBeginEvents = false;
		b3Array_Clear( world->bodyMoveEvents );
		b3Array_Clear( world->sensorBeginEvents );
		b3Array_Clear( world->contactHitEvents );
		b3Array_Clear( world->contactImpulseEvents );
		b3Array_Clear( world->jointEvents );

		world->profile = (b3Profile){ 0 };
	}

	world->locked = true;

	b3StepContext* context = world->stepContext;
	b3Semaphore* batchSemaphore = context->batchSemaphore;
	b3Semaphore* treeSemaphore = context->treeSemaphore;
	memset( context, 0, sizeof( b3StepContext ) );
	context->batchSemaphore = batchSemaphore;
	context->treeSemaphore = treeSemaphore;
	context->signalSemaphores = signalSemaphores;
	B3_ASSERT( signalSemaphores == false || ( batchSemaphore != NULL && treeSemaphore != NULL ) );

	context->world = world;
	context->dt = timeStep;
	context->subStepCount = subStepCount;
	context->collideOnly = collideOnly;
	context->phase = b3_stepBegin;
	context->stepTicks = b3GetTicks();

	{
		b3Capacity* c = &world->maxCapacity;
		c->staticShapeCount = b3MaxInt( c->staticShapeCount, world->broadPhase.trees[b3_staticBody].proxyCount );
		c->dynamicShapeCount = b3MaxInt( c->dynamicShapeCount, world->broadPhase.trees[b3_dynamicBody].proxyCount );

		int staticBodyCount = b3GetSolverSet( world, b3_staticSet )->bodySims.count;
		c->staticBodyCount = b3MaxInt( c->staticBodyCount, staticBodyCount );

		// this includes kinematic bodies
		int totalBodyCount = b3GetIdCount( &world->bodyIdPool );
		c->dynamicBodyCount = b3MaxInt( c->dynamicBodyCount, totalBodyCount - staticBodyCount );

		int totalContactCount = b3GetIdCount( &world->contactIdPool );
		c->contactCount = b3MaxInt( c->contactCount, totalContactCount );
	}

	return b3AdvanceStep( world );
}

static b3TaskBatch b3ContinueStepInternal( b3World* world )
{
	b3StepContext* context = world->stepContext;
	B3_UNUSED( context );
	B3_ASSERT( b3AtomicLoadInt( &context->pendingCount ) == 0 );
	B3_ASSERT( context->joinTree == false || b3AtomicLoadInt( &context->treePending ) == 0 );
	return b3AdvanceStep( world );
}

typedef struct b3StepDriver
{
	b3World* world;
	void* treeTask;
	int enqueueCount;
	bool useFinish;
} b3StepDriver;

static void b3RunTaskBatch( b3StepDriver* driver, b3TaskBatch batch )
{
	b3World* world = driver->world;
	void* userContext = world->userTaskContext;

	void* handles[B3_STEP_TASK_CAPACITY];
	bool waitBatch = false;
	int lastIndex = batch.count - 1;
	B3_ASSERT( 0 <= lastIndex && lastIndex < B3_STEP_TASK_CAPACITY );

	for ( int i = 0; i < lastIndex; ++i )
	{
		const b3Task* task = batch.tasks + i;
		void* handle = NULL;
		if ( driver->enqueueCount < B3_MAX_TASKS )
		{
			handle = world->enqueueTaskFcn( task->fcn, task->context, userContext, task->type );
			driver->enqueueCount += 1;
		}
		else
		{
			task->fcn( task->context );
		}

		if ( task->deferred )
		{
			B3_ASSERT( driver->treeTask == NULL );
			driver->treeTask = handle;
			handles[i] = NULL;
		}
		else
		{
			handles[i] = handle;
			waitBatch = true;
		}
	}

	const b3Task* lastTask = batch.tasks + lastIndex;
	waitBatch = waitBatch || lastTask->deferred == false;
	lastTask->fcn( lastTask->context );

	if ( driver->useFinish )
	{
		for ( int i = 0; i < lastIndex; ++i )
		{
			if ( handles[i] != NULL )
			{
				world->finishTaskFcn( handles[i], userContext );
			}
		}
	}
	else if ( waitBatch )
	{
		b3WaitSemaphore( world->stepContext->batchSemaphore );
	}

	if ( batch.joinCount > 0 )
	{
		if ( driver->useFinish )
		{
			if ( driver->treeTask != NULL )
			{
				world->finishTaskFcn( driver->treeTask, userContext );
			}
		}
		else
		{
			b3WaitSemaphore( world->stepContext->treeSemaphore );
		}

		driver->treeTask = NULL;
	}
}

// Runs a step, or the start of one for b3World_Collide, to the end on the world's task system.
static void b3RunStep( b3World* world, b3WorldId worldId, float timeStep, int subStepCount, bool collideOnly )
{
	if ( world->useScheduler )
	{
		if ( world->scheduler == NULL )
		{
			world->scheduler = b3CreateScheduler( world->workerCount );
			world->userTaskContext = world->scheduler;
		}

		b3ResetScheduler( world->scheduler );
	}

	b3StepDriver driver = {
		.world = world,
		.treeTask = NULL,
		.enqueueCount = 0,
		.useFinish = world->finishTaskFcn != NULL,
	};

	b3TaskBatch batch = b3StartStep( world, worldId, timeStep, subStepCount, driver.useFinish == false, collideOnly );
	while ( batch.count > 0 )
	{
		switch ( world->stepContext->phase )
		{
			case b3_stepCrossPairs:
			case b3_stepSelfPairs:
			case b3_stepSweepPairs:
			{
				b3TracyCZoneNC( find_pairs, "Find Pairs", b3_colorMediumSlateBlue, true );
				b3RunTaskBatch( &driver, batch );
				b3TracyCZoneEnd( find_pairs );
			}
			break;

			case b3_stepCollide:
			{
				b3TracyCZoneNC( collide, "Narrow Phase", b3_colorDarkOrchid, true );
				b3RunTaskBatch( &driver, batch );
				b3TracyCZoneEnd( collide );
			}
			break;

			case b3_stepSolve:
			{
				b3TracyCZoneNC( solve_constraints, "Solve Constraints", b3_colorIndigo, true );
				b3RunTaskBatch( &driver, batch );
				b3TracyCZoneEnd( solve_constraints );
			}
			break;

			case b3_stepFinalize:
			{
				b3TracyCZoneNC( update_transforms, "Update Transforms", b3_colorMediumSeaGreen, true );
				b3RunTaskBatch( &driver, batch );
				b3TracyCZoneEnd( update_transforms );
			}
			break;

			case b3_stepBullets:
			{
				b3TracyCZoneNC( bullets, "Bullets", b3_colorDarkGoldenRod, true );
				b3RunTaskBatch( &driver, batch );
				b3TracyCZoneEnd( bullets );
			}
			break;

			case b3_stepSensors:
			{
				b3TracyCZoneNC( sensors, "Sensors", b3_colorMediumPurple, true );
				b3RunTaskBatch( &driver, batch );
				b3TracyCZoneEnd( sensors );
			}
			break;

			default:
				B3_ASSERT( false );
				break;
		}

		batch = b3ContinueStepInternal( world );
	}

	B3_ASSERT( driver.treeTask == NULL );
	world->stepContext->enqueueCount = driver.enqueueCount;
}

void b3World_Step( b3WorldId worldId, float timeStep, int subStepCount )
{
	B3_CHECK_INPUT( b3IsValidFloat( timeStep ) );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	b3TracyCZoneNC( world_step, "Step", b3_colorBox2DGreen, true );
	b3RunStep( world, worldId, timeStep, subStepCount, false );
	b3TracyCZoneEnd( world_step );
}

void b3World_Collide( b3WorldId worldId, float timeStep )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	b3TracyCZoneNC( world_collide, "Collide", b3_colorBox2DGreen, true );

	timeStep = b3IsValidFloat( timeStep ) && timeStep > 0.0f ? timeStep : 0.0f;
	world->preCollideTime = timeStep;
	b3RefreshPreCollideBodies( world );
	b3RunStep( world, worldId, timeStep, 0, true );
	b3TracyCZoneEnd( world_collide );
}

void b3World_EnablePreCollideSweep( b3WorldId worldId, bool flag )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldEnablePreCollideSweep, worldId, flag );
	world->preCollideSweep = flag;
}

bool b3World_IsPreCollideSweepEnabled( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world != NULL && world->preCollideSweep;
}

b3TaskBatch b3World_BeginStep( b3WorldId worldId, float timeStep, int subStepCount )
{
	B3_CHECK_INPUT_RETURN( b3IsValidFloat( timeStep ), (b3TaskBatch){ 0 } );

	b3World* world = b3GetWorldFromId( worldId );
	B3_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return (b3TaskBatch){ 0 };
	}

	return b3StartStep( world, worldId, timeStep, subStepCount, false, false );
}

b3TaskBatch b3World_ContinueStep( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	b3StepContext* context = world->stepContext;
	B3_ASSERT( world->locked && context->phase != b3_stepIdle );
	if ( context->phase == b3_stepIdle )
	{
		return (b3TaskBatch){ 0 };
	}

	return b3ContinueStepInternal( world );
}

typedef struct DrawContext
{
	b3World* world;
	b3DebugDraw* draw;
} DrawContext;

static bool DrawQueryCallback( int proxyId, uint64_t userData, void* context )
{
	int shapeId = (int)userData;

	B3_UNUSED( proxyId );

	struct DrawContext* drawContext = (DrawContext*)context;
	b3World* world = drawContext->world;
	b3DebugDraw* draw = drawContext->draw;

	b3Shape* shape = b3Array_Get( world->shapes, shapeId );
	B3_ASSERT( shape->id == shapeId );

	b3SetBit( &world->debugBodySet, shape->bodyId );

	if ( draw->drawShapes )
	{
		b3Body* body = b3Array_Get( world->bodies, shape->bodyId );
		b3BodySim* bodySim = b3GetBodySim( world, body );

		b3HexColor color;

		const b3SurfaceMaterial* surfaceMaterial = b3GetShapeMaterials( shape );
		if ( surfaceMaterial[0].customColor != 0 )
		{
			// May already carry a packed material preset, pass through unchanged
			color = (b3HexColor)surfaceMaterial[0].customColor;
		}
		else
		{
			// Hue carries the state, material carries its energy. Calm matte for the
			// resting masses, glossy for fast bodies, metallic for the driven kinematic.
			// Diagnostic states keep a saturated hue and the default material so they pop.
			b3HexColor rgb;
			b3DebugMaterial material = b3_debugMaterialDefault;

			if ( body->type == b3_dynamicBody && body->mass == 0.0f )
			{
				// Bad body
				rgb = b3_colorRed;
			}
			else if ( body->setIndex == b3_disabledSet )
			{
				rgb = b3_colorSlateGray;
			}
			else if ( shape->sensorIndex != B3_NULL_INDEX )
			{
				rgb = b3_colorWheat;
			}
			else if ( bodySim->flags & b3_hadTimeOfImpact )
			{
				rgb = b3_colorLime;
			}
			else if ( ( bodySim->flags & b3_isBullet ) && body->setIndex == b3_awakeSet )
			{
				rgb = b3_colorTurquoise;
			}
			else if ( body->flags & b3_isSpeedCapped )
			{
				rgb = b3_colorYellow;
			}
			else if ( bodySim->flags & b3_isFast )
			{
				rgb = b3_colorOrange;
				material = b3_debugMaterialGlossy;
			}
			else if ( body->type == b3_staticBody )
			{
				rgb = b3_colorDarkGray;
				material = b3_debugMaterialMatte;
			}
			else if ( body->type == b3_kinematicBody )
			{
				if ( body->setIndex == b3_awakeSet )
				{
					rgb = b3_colorSteelBlue;
					material = b3_debugMaterialMetallic;
				}
				else
				{
					rgb = b3_colorLightSteelBlue;
					material = b3_debugMaterialMatte;
				}
			}
			else if ( body->setIndex == b3_awakeSet )
			{
				rgb = b3_colorTan;
				material = b3_debugMaterialSoft;
			}
			else
			{
				rgb = b3_colorLightSlateGray;
				material = b3_debugMaterialDead;
			}

			color = (b3HexColor)b3MakeDebugColor( rgb, material );
		}

		if ( shape->userShape == NULL && world->createDebugShape != NULL )
		{
			b3DebugShape debugShape = { 0 };
			debugShape.shapeId = (b3ShapeId){
				.world0 = world->worldId,
				.index1 = shapeId + 1,
				.generation = shape->generation,
			};
			debugShape.type = shape->type;

			switch ( shape->type )
			{
				case b3_capsuleShape:
					debugShape.capsule = &shape->capsule;
					shape->userShape = world->createDebugShape( &debugShape, world->userDebugShapeContext );
					break;
				case b3_compoundShape:
					debugShape.compound = shape->compound;
					shape->userShape = world->createDebugShape( &debugShape, world->userDebugShapeContext );
					break;
				case b3_heightShape:
					debugShape.heightField = shape->heightField;
					shape->userShape = world->createDebugShape( &debugShape, world->userDebugShapeContext );
					break;
				case b3_hullShape:
					debugShape.hull = shape->hull;
					shape->userShape = world->createDebugShape( &debugShape, world->userDebugShapeContext );
					break;
				case b3_meshShape:
					debugShape.mesh = &shape->mesh;
					shape->userShape = world->createDebugShape( &debugShape, world->userDebugShapeContext );
					break;
				case b3_sphereShape:
					debugShape.sphere = &shape->sphere;
					shape->userShape = world->createDebugShape( &debugShape, world->userDebugShapeContext );
					break;
				default:
					B3_ASSERT( false );
					break;
			}
		}

		if ( shape->userShape != NULL )
		{
			draw->DrawShapeFcn( shape->userShape, bodySim->transform, color, draw->context );
		}
	}

	if ( draw->drawBounds )
	{
		draw->DrawBoundsFcn( world->fatAABBs.data[shapeId], b3_colorGold, draw->context );
	}

	return true;
}

void b3World_Draw( b3WorldId worldId, b3DebugDraw* draw, uint64_t maskBits )
{
	B3_CHECK_INPUT( b3IsValidAABB( draw->drawingBounds ) );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	float lengthScale = b3GetLengthUnitsPerMeter();
	float axisScale = 0.3f * lengthScale;
	b3HexColor farColor = b3_colorDarkBlue;
	b3HexColor speculativeColor = b3_colorBlue;
	b3HexColor addColor = b3_colorLimeGreen;
	b3HexColor persistColor = b3_colorLightBlue;
	// b3HexColor normalColors[3] = { b3_colorLightGray, b3_colorLightSalmon, b3_colorLightSeaGreen };
	b3HexColor impulseColor = b3_colorMagenta;
	b3HexColor frictionColor = b3_colorYellow;

	b3HexColor graphColors[B3_GRAPH_COLOR_COUNT] = {
		b3_colorRed,	b3_colorOrange, b3_colorYellow,	   b3_colorGreen,	  b3_colorCyan,		b3_colorBlue,
		b3_colorViolet, b3_colorPink,	b3_colorChocolate, b3_colorGoldenRod, b3_colorCoral,	b3_colorRosyBrown,
		b3_colorAqua,	b3_colorPeru,	b3_colorLime,	   b3_colorGold,	  b3_colorPlum,		b3_colorSnow,
		b3_colorTeal,	b3_colorKhaki,	b3_colorSalmon,	   b3_colorPeachPuff, b3_colorHoneyDew, b3_colorBlack,
	};

	int bodyCapacity = b3GetIdCapacity( &world->bodyIdPool );
	b3SetBitCountAndClear( &world->debugBodySet, bodyCapacity );

	int jointCapacity = b3GetIdCapacity( &world->jointIdPool );
	b3SetBitCountAndClear( &world->debugJointSet, jointCapacity );

	int contactCapacity = b3GetIdCapacity( &world->contactIdPool );
	b3SetBitCountAndClear( &world->debugContactSet, contactCapacity );

	int islandCapacity = b3GetIdCapacity( &world->islandIdPool );
	b3SetBitCountAndClear( &world->debugIslandSet, islandCapacity );

	struct DrawContext drawContext = { world, draw };

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3DynamicTree_Query( world->broadPhase.trees + i, draw->drawingBounds, maskBits, false, DrawQueryCallback, &drawContext );
	}

	uint32_t wordCount = world->debugBodySet.blockCount;
	uint64_t* bits = world->debugBodySet.bits;
	for ( uint32_t wordIndex = 0; wordIndex < wordCount; ++wordIndex )
	{
		uint64_t word = bits[wordIndex];
		while ( word != 0 )
		{
			uint32_t ctz = b3CTZ64( word );
			int bodyId = (int)( 64 * wordIndex + ctz );

			b3Body* body = b3Array_Get( world->bodies, bodyId );
			b3BodySim* bodySim = b3GetBodySim( world, body );

			if ( draw->drawBodyNames && body->nameId != B3_NULL_NAME )
			{
				b3Vec3 offset = { 0.05f, 0.05f, 0.05f };
				b3WorldTransform transform = { bodySim->center, bodySim->transform.q };
				b3Pos p = b3TransformWorldPoint( transform, offset );
				const char* name = b3FindName( &world->names, body->nameId );
				if ( name != NULL )
				{
					draw->DrawStringFcn( p, name, b3_colorWhite, draw->context );
				}
			}

			if ( draw->drawMass )
			{
				b3WorldTransform transform = { bodySim->center, bodySim->transform.q };
				draw->DrawTransformFcn( transform, draw->context );

				if ( body->type == b3_dynamicBody )
				{
					b3Vec3 offset = { 0.05f, 0.05f, 0.05f };
					b3Pos p = b3TransformWorldPoint( transform, offset );
					char buffer[32];
					snprintf( buffer, 32, "%.2f", body->mass );
					draw->DrawStringFcn( p, buffer, b3_colorWhite, draw->context );
				}
			}

			if ( draw->drawSleep )
			{
				b3BodyState* bodyState = b3GetBodyState( world, body );

				if ( bodyState != NULL )
				{
					b3HexColor colors[4] = { b3_colorBlue, b3_colorSkyBlue, b3_colorOrange, b3_colorRed };

					b3HexColor color = b3_colorBlack;
					if ( body->sleepThreshold > 0.0f )
					{
						float ratio = body->sleepVelocity / body->sleepThreshold;
						int index = b3ClampInt( (int)ratio, 0, 3 );
						color = colors[index];
					}

					b3Pos center = bodySim->center;
					draw->DrawPointFcn( center, 10.0f, color, draw->context );

					b3Vec3 offset = { 0.1f, 0.1f, 0.1f };
					b3Pos p = b3OffsetPos( center, offset );

					char buffer[32];
					snprintf( buffer, 32, "  %.3f", body->sleepVelocity );
					draw->DrawStringFcn( p, buffer, color, draw->context );
				}
			}

			if ( draw->drawJoints )
			{
				int jointKey = body->headJointKey;
				while ( jointKey != B3_NULL_INDEX )
				{
					int jointId = jointKey >> 1;
					int edgeIndex = jointKey & 1;
					b3Joint* joint = b3Array_Get( world->joints, jointId );

					// avoid double draw
					if ( b3GetBit( &world->debugJointSet, jointId ) == false )
					{
						b3DrawJoint( draw, world, joint );
						b3SetBit( &world->debugJointSet, jointId );
					}

					jointKey = joint->edges[edgeIndex].nextKey;
				}
			}

			const float speculativeDistance = B3_SPECULATIVE_DISTANCE;
			if ( draw->drawContacts && body->type == b3_dynamicBody && body->setIndex == b3_awakeSet )
			{
				int contactKey = body->headContactKey;
				while ( contactKey != B3_NULL_INDEX )
				{
					int contactId = contactKey >> 1;
					int edgeIndex = contactKey & 1;
					b3Contact* contact = b3Array_Get( world->contacts, contactId );
					contactKey = contact->edges[edgeIndex].nextKey;

					if ( contact->setIndex != b3_awakeSet || contact->colorIndex == B3_NULL_INDEX )
					{
						continue;
					}

					// avoid double draw
					if ( b3GetBit( &world->debugContactSet, contactId ) == false )
					{
						b3Body* bodyA = b3Array_Get( world->bodies, contact->edges[0].bodyId );
						b3BodySim* bodySimA = b3GetBodySim( world, bodyA );
						b3Body* bodyB = b3Array_Get( world->bodies, contact->edges[1].bodyId );
						b3BodySim* bodySimB = b3GetBodySim( world, bodyB );

						const b3Manifold* manifolds = contact->manifolds;
						for ( int manifoldIndex = 0; manifoldIndex < contact->manifoldCount; ++manifoldIndex )
						{
							const b3Manifold* manifold = manifolds + manifoldIndex;
							B3_ASSERT( manifold->pointCount > 0 );

							b3Vec3 normal = manifold->normal;

							// Average the anchors not the world points so the friction center stays exact far from the origin
							b3Pos contactCenter = draw->drawAnchorA ? bodySimA->center : bodySimB->center;
							b3Vec3 frictionAnchor = b3Vec3_zero;
							float totalWeight = 0.0f;
							float invTau = 1.0f / B3_SPECULATIVE_DISTANCE;

							const b3ManifoldPoint* points = manifold->points;
							for ( int pointIndex = 0; pointIndex < manifold->pointCount; ++pointIndex )
							{
								const b3ManifoldPoint* mp = points + pointIndex;

								char buffer[32];

								b3Vec3 anchor = draw->drawAnchorA ? mp->anchorA : mp->anchorB;
								b3Pos p = b3OffsetPos( contactCenter, anchor );

								// See similar friction anchor weights in b3PrepareContacts_Mesh.
								float weight = b3ClampFloat( 2.0f - mp->separation * invTau, B3_MIN_FRICTION_WEIGHT, 1.0f );
								frictionAnchor = b3MulAdd( frictionAnchor, weight, anchor );
								totalWeight += weight;

								if ( draw->drawContactNormals )
								{
									b3Pos p1 = p;
									b3Pos p2 = b3OffsetPos( p1, b3MulSV( axisScale, normal ) );
									draw->DrawSegmentFcn( p1, p2, b3_colorLightGray, draw->context );

									snprintf( buffer, B3_ARRAY_COUNT( buffer ), "   %.2f", 100.0f * mp->separation );
									draw->DrawStringFcn( p, buffer, b3_colorWhite, draw->context );
								}
								else if ( draw->drawContactForces )
								{
									// Hack inv_dt for single step debugging
									float inv_dt = world->inv_dt > 0.0f ? world->inv_dt : 60.0f;
									float force = mp->totalNormalImpulse * inv_dt;
									b3Pos p1 = p;
									b3Pos p2 = b3OffsetPos( p1, b3MulSV( draw->forceScale * force, normal ) );
									draw->DrawSegmentFcn( p1, p2, impulseColor, draw->context );
									snprintf( buffer, B3_ARRAY_COUNT( buffer ), "  %.1f", force );
									draw->DrawStringFcn( p1, buffer, b3_colorWhite, draw->context );
								}
								else if ( draw->drawContactFeatures )
								{
									snprintf( buffer, B3_ARRAY_COUNT( buffer ), "   %#X", mp->featureId );
									draw->DrawStringFcn( p, buffer, b3_colorWhite, draw->context );
								}

								if ( draw->drawGraphColors )
								{
									// graph color
									float pointSize = contact->colorIndex == B3_OVERFLOW_INDEX ? 15.0f : 10.0f;
									draw->DrawPointFcn( p, pointSize, graphColors[contact->colorIndex], draw->context );
									// g_draw.DrawString(point->position, "%d", point->color);
								}
								else if ( mp->persisted == false )
								{
									// Add
									draw->DrawPointFcn( p, 20.0f, addColor, draw->context );
								}
								else if ( mp->separation > speculativeDistance )
								{
									// Speculative
									draw->DrawPointFcn( p, 10.0f, farColor, draw->context );
								}
								else if ( mp->separation > 0.0f )
								{
									// Speculative
									draw->DrawPointFcn( p, 10.0f, speculativeColor, draw->context );
								}
								else
								{
									// Persist
									draw->DrawPointFcn( p, 10.0f, persistColor, draw->context );
								}
							}

							if ( draw->drawContactForces )
							{
								// Hack inv_dt for single step debugging
								float inv_dt = world->inv_dt > 0.0f ? world->inv_dt : 60.0f;
								frictionAnchor = b3MulSV( 1.0f / totalWeight, frictionAnchor );
								b3Pos p1 = b3OffsetPos( contactCenter, frictionAnchor );
								b3Vec3 frictionForce = b3MulSV( 0.5f * inv_dt, manifold->frictionImpulse );
								b3Pos p2 = b3OffsetPos( p1, b3MulSV( draw->forceScale, frictionForce ) );
								draw->DrawSegmentFcn( p1, p2, frictionColor, draw->context );
								draw->DrawPointFcn( p1, 5.0f, frictionColor, draw->context );

								p1 = b3OffsetPos( p1, b3MulSV( 0.05f * lengthScale, normal ) );
								char buffer[32];
								snprintf( buffer, B3_ARRAY_COUNT( buffer ), "%.2f", b3Length( frictionForce ) );
								draw->DrawStringFcn( p1, buffer, b3_colorWhite, draw->context );
							}
						}

						b3SetBit( &world->debugContactSet, contactId );
					}

					contactKey = contact->edges[edgeIndex].nextKey;
				}
			}

			if ( draw->drawIslands )
			{
				int islandId = body->islandId;
				if ( islandId != B3_NULL_INDEX && b3GetBit( &world->debugIslandSet, islandId ) == false )
				{
					b3Island* island = world->islands.data + islandId;
					if ( island->setIndex == B3_NULL_INDEX )
					{
						continue;
					}

					int shapeCount = 0;
					b3AABB aabb = {
						.lowerBound = { FLT_MAX, FLT_MAX, FLT_MAX },
						.upperBound = { -FLT_MAX, -FLT_MAX, -FLT_MAX },
					};

					for ( int b = 0; b < island->bodies.count; ++b )
					{
						int islandBodyId = island->bodies.data[b];
						b3Body* islandBody = b3Array_Get( world->bodies, islandBodyId );
						int shapeId = islandBody->headShapeId;
						while ( shapeId != B3_NULL_INDEX )
						{
							b3Shape* shape = b3Array_Get( world->shapes, shapeId );
							aabb = b3AABB_Union( aabb, world->fatAABBs.data[shapeId] );
							shapeCount += 1;
							shapeId = shape->nextShapeId;
						}
					}

					if ( shapeCount > 0 )
					{
						draw->DrawBoundsFcn( aabb, b3_colorOrangeRed, draw->context );
					}

					b3SetBit( &world->debugIslandSet, islandId );
				}
			}

			// Clear the smallest set bit
			word = word & ( word - 1 );
		}
	}

	char buffer[32] = { 0 };
	float lengthUnits = b3GetLengthUnitsPerMeter();
	b3Vec3 offset = { 0.002f * lengthUnits, 0.002f * lengthUnits, 0.002f * lengthUnits };
	for ( int i = 0; i < world->workerCount; ++i )
	{
		int pointCount = world->taskContexts.data[i].pointCount;
		b3DebugPoint* points = world->taskContexts.data[i].points;
		for ( int j = 0; j < pointCount; ++j )
		{
			b3DebugPoint* point = points + j;
			b3Pos p = point->p;
			draw->DrawPointFcn( p, 5.0f, point->color, draw->context );
			snprintf( buffer, 32, "   %d, %.2f", point->label, point->value );
			b3Pos ps = b3OffsetPos( p, offset );
			draw->DrawStringFcn( ps, buffer, point->color, draw->context );
		}

		int lineCount = world->taskContexts.data[i].lineCount;
		b3DebugLine* lines = world->taskContexts.data[i].lines;
		for ( int j = 0; j < lineCount; ++j )
		{
			b3DebugLine* line = lines + j;
			b3Pos p1 = line->p1;
			b3Pos p2 = line->p2;
			draw->DrawSegmentFcn( p1, p2, line->color, draw->context );
			draw->DrawPointFcn( p1, 10.0f, line->color, draw->context );
			snprintf( buffer, 32, "%d", line->label );
			b3Pos ps = b3OffsetPos( p1, offset );
			draw->DrawStringFcn( ps, buffer, line->color, draw->context );
		}
	}
}

b3AABB b3World_GetBounds( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return (b3AABB){ 0 };
	}

	b3AABB worldBounds = { 0 };
	bool haveBounds = false;

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3DynamicTree* tree = world->broadPhase.trees + i;
		if ( b3DynamicTree_GetProxyCount( tree ) == 0 )
		{
			continue;
		}

		b3AABB bounds = b3DynamicTree_GetRootBounds( world->broadPhase.trees + i );

		if ( haveBounds )
		{
			worldBounds = b3AABB_Union( worldBounds, bounds );
		}
		else
		{
			worldBounds = bounds;
			haveBounds = true;
		}
	}

	return worldBounds;
}

b3BodyEvents b3World_GetBodyEvents( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return (b3BodyEvents){ 0 };
	}

	int count = world->bodyMoveEvents.count;
	b3BodyEvents events = { world->bodyMoveEvents.data, count };
	return events;
}

b3SensorEvents b3World_GetSensorEvents( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return (b3SensorEvents){ 0 };
	}

	// Careful to use previous buffer
	int endEventArrayIndex = 1 - world->endEventArrayIndex;

	int beginCount = world->sensorBeginEvents.count;
	int endCount = world->sensorEndEvents[endEventArrayIndex].count;

	b3SensorEvents events = {
		.beginEvents = world->sensorBeginEvents.data,
		.endEvents = world->sensorEndEvents[endEventArrayIndex].data,
		.beginCount = beginCount,
		.endCount = endCount,
	};
	return events;
}

b3ContactEvents b3World_GetContactEvents( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return (b3ContactEvents){ 0 };
	}

	// Careful to use previous buffer
	int endEventArrayIndex = 1 - world->endEventArrayIndex;

	int beginCount = world->contactBeginEvents.count;
	int endCount = world->contactEndEvents[endEventArrayIndex].count;
	int hitCount = world->contactHitEvents.count;

	b3ContactEvents events = {
		.beginEvents = world->contactBeginEvents.data,
		.endEvents = world->contactEndEvents[endEventArrayIndex].data,
		.hitEvents = world->contactHitEvents.data,
		.beginCount = beginCount,
		.endCount = endCount,
		.hitCount = hitCount,
		.impulseEvents = world->contactImpulseEvents.data,
		.impulseCount = world->contactImpulseEvents.count,
	};

	return events;
}

void b3World_BeginBulkCreate( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world != NULL )
	{
		b3BroadPhase_BeginBulk( &world->broadPhase );
	}
}

void b3World_EndBulkCreate( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world != NULL )
	{
		b3BroadPhase_EndBulk( &world->broadPhase );
	}
}

void b3World_EnableContactImpulseEvents( b3WorldId worldId, bool flag )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	world->enableContactImpulseEvents = flag;
}

b3JointEvents b3World_GetJointEvents( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return (b3JointEvents){ 0 };
	}

	int count = world->jointEvents.count;
	b3JointEvents events = { world->jointEvents.data, count };
	return events;
}

bool b3World_IsValid( b3WorldId id )
{
	b3World* world = b3TryGetWorldSlot( id.index1 - 1 );
	if ( world == NULL )
	{
		return false;
	}

	if ( world->worldId != id.index1 - 1 )
	{
		// world is not allocated
		return false;
	}

	return id.generation == world->generation;
}

bool b3Body_IsValid( b3BodyId id )
{
	b3World* world = b3TryGetWorldSlot( id.world0 );
	if ( world == NULL )
	{
		// invalid world
		return false;
	}

	if ( world->worldId != id.world0 )
	{
		// world is free
		return false;
	}

	if ( id.index1 < 1 || world->bodies.count < id.index1 )
	{
		// invalid index
		return false;
	}

	b3Body* body = world->bodies.data + ( id.index1 - 1 );
	if ( body->setIndex == B3_NULL_INDEX )
	{
		// this was freed
		return false;
	}

	B3_ASSERT( body->localIndex != B3_NULL_INDEX );

	if ( body->generation != id.generation )
	{
		// this id is orphaned
		return false;
	}

	return true;
}

bool b3Shape_IsValid( b3ShapeId id )
{
	b3World* world = b3TryGetWorldSlot( id.world0 );
	if ( world == NULL )
	{
		return false;
	}

	if ( world->worldId != id.world0 )
	{
		// world is free
		return false;
	}

	int shapeId = id.index1 - 1;
	if ( shapeId < 0 || world->shapes.count <= shapeId )
	{
		return false;
	}

	b3Shape* shape = world->shapes.data + shapeId;
	if ( shape->id == B3_NULL_INDEX )
	{
		// shape is free
		return false;
	}

	B3_ASSERT( shape->id == shapeId );

	return id.generation == shape->generation;
}

bool b3Joint_IsValid( b3JointId id )
{
	b3World* world = b3TryGetWorldSlot( id.world0 );
	if ( world == NULL )
	{
		return false;
	}

	if ( world->worldId != id.world0 )
	{
		// world is free
		return false;
	}

	int jointId = id.index1 - 1;
	if ( jointId < 0 || world->joints.count <= jointId )
	{
		return false;
	}

	b3Joint* joint = world->joints.data + jointId;
	if ( joint->jointId == B3_NULL_INDEX )
	{
		// joint is free
		return false;
	}

	B3_ASSERT( joint->jointId == jointId );

	return id.generation == joint->generation;
}

bool b3Contact_IsValid( b3ContactId id )
{
	b3World* world = b3TryGetWorldSlot( id.world0 );
	if ( world == NULL )
	{
		return false;
	}

	if ( world->worldId != id.world0 )
	{
		// world is free
		return false;
	}

	int contactId = id.index1 - 1;
	if ( contactId < 0 || world->contacts.count <= contactId )
	{
		return false;
	}

	b3Contact* contact = world->contacts.data + contactId;
	if ( contact->contactId == B3_NULL_INDEX )
	{
		// contact is free
		return false;
	}

	B3_ASSERT( contact->contactId == contactId );

	return id.generation == contact->generation;
}

void b3World_EnableSleeping( b3WorldId worldId, bool flag )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	if ( flag == world->enableSleep )
	{
		return;
	}

	B3_REC( world, WorldEnableSleeping, worldId, flag );

	world->enableSleep = flag;

	if ( flag == false )
	{
		int setCount = b3GetSolverSetCount( world );
		for ( int i = b3_firstSleepingSet; i < setCount; ++i )
		{
			b3SolverSet* set = b3GetSolverSet( world, i );
			if ( set->bodySims.count > 0 )
			{
				b3WakeSolverSet( world, i );
			}
		}
	}
}

bool b3World_IsSleepingEnabled( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->enableSleep;
}

void b3World_EnableWarmStarting( b3WorldId worldId, bool flag )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldEnableWarmStarting, worldId, flag );

	world->enableWarmStarting = flag;
}

bool b3World_IsWarmStartingEnabled( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->enableWarmStarting;
}

void b3World_EnableSSE2Fallback( b3WorldId worldId, bool flag )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	world->simdWidth = flag ? 4 : b3GetSIMDWidth();
}

int b3World_GetAwakeBodyCount( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return 0;
	}
	b3SolverSet* awakeSet = b3GetSolverSet( world, b3_awakeSet );
	return awakeSet->bodySims.count;
}

void b3World_EnableContinuous( b3WorldId worldId, bool flag )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldEnableContinuous, worldId, flag );

	world->enableContinuous = flag;
}

bool b3World_IsContinuousEnabled( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->enableContinuous;
}

void b3World_SetRestitutionThreshold( b3WorldId worldId, float value )
{
	B3_CHECK_INPUT( b3IsValidFloat( value ) );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldSetRestitutionThreshold, worldId, value );

	world->restitutionThreshold = b3ClampFloat( value, 0.0f, FLT_MAX );
}

float b3World_GetRestitutionThreshold( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->restitutionThreshold;
}

void b3World_SetRestitutionIterations( b3WorldId worldId, int iterations )
{
	B3_CHECK_INPUT( iterations >= 0 );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	iterations = b3ClampInt( iterations, 0, B3_MAX_RESTITUTION_ITERATIONS );
	if ( iterations == world->restitutionIterations )
	{
		return;
	}

	B3_REC( world, WorldSetRestitutionIterations, worldId, iterations );

	world->restitutionIterations = iterations;
}

int b3World_GetRestitutionIterations( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->restitutionIterations;
}

void b3World_EnableRestitutionPropagation( b3WorldId worldId, bool flag )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	if ( flag == world->enableRestitutionPropagation )
	{
		return;
	}

	B3_REC( world, WorldEnableRestitutionPropagation, worldId, flag );

	world->enableRestitutionPropagation = flag;
}

bool b3World_IsRestitutionPropagationEnabled( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->enableRestitutionPropagation;
}

void b3World_SetHitEventThreshold( b3WorldId worldId, float value )
{
	B3_CHECK_INPUT( b3IsValidFloat( value ) );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldSetHitEventThreshold, worldId, value );

	world->hitEventThreshold = b3ClampFloat( value, 0.0f, FLT_MAX );
}

float b3World_GetHitEventThreshold( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->hitEventThreshold;
}

void b3World_SetContactTuning( b3WorldId worldId, float hertz, float dampingRatio, float contactSpeed )
{
	B3_CHECK_INPUT( b3IsValidFloat( hertz ) );
	B3_CHECK_INPUT( b3IsValidFloat( dampingRatio ) );
	B3_CHECK_INPUT( b3IsValidFloat( contactSpeed ) );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldSetContactTuning, worldId, hertz, dampingRatio, contactSpeed );

	world->contactHertz = b3ClampFloat( hertz, 0.0f, FLT_MAX );
	world->contactDampingRatio = b3ClampFloat( dampingRatio, 0.0f, FLT_MAX );
	world->contactSpeed = b3ClampFloat( contactSpeed, 0.0f, FLT_MAX );
}

void b3World_SetContactRecycleDistance( b3WorldId worldId, float recycleDistance )
{
	B3_CHECK_INPUT( b3IsValidFloat( recycleDistance ) );

	b3World* world = b3GetWorldFromId( worldId );
	B3_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return;
	}

	B3_REC( world, WorldSetContactRecycleDistance, worldId, recycleDistance );

	world->contactRecycleDistance = b3ClampFloat( recycleDistance, 0.0f, FLT_MAX );
}

float b3World_GetContactRecycleDistance( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->contactRecycleDistance;
}

void b3World_SetMaximumLinearSpeed( b3WorldId worldId, float maximumLinearSpeed )
{
	B3_CHECK_INPUT( b3IsValidFloat( maximumLinearSpeed ) && maximumLinearSpeed > 0.0f );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldSetMaximumLinearSpeed, worldId, maximumLinearSpeed );

	world->maxLinearSpeed = maximumLinearSpeed;
}

float b3World_GetMaximumLinearSpeed( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->maxLinearSpeed;
}

void b3World_SetIsotropicInertiaTolerance( b3WorldId worldId, float tolerance )
{
	B3_CHECK_INPUT( b3IsValidFloat( tolerance ) );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldSetIsotropicInertiaTolerance, worldId, tolerance );

	world->isotropicInertiaTolerance = b3ClampFloat( tolerance, 0.0f, 1.0f );
}

float b3World_GetIsotropicInertiaTolerance( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->isotropicInertiaTolerance;
}

b3Profile b3World_GetProfile( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return (b3Profile){ 0 };
	}
	return world->profile;
}

b3Capacity b3World_GetMaxCapacity( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return (b3Capacity){ 0 };
	}
	return world->maxCapacity;
}

void b3World_SetUserData( b3WorldId worldId, void* userData )
{
	b3World* world = b3GetWorldFromId( worldId );
	world->userData = userData;
}

void* b3World_GetUserData( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->userData;
}

void b3World_SetFrictionCallback( b3WorldId worldId, b3FrictionCallback* callback )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	world->frictionCallback = callback != NULL ? callback : b3DefaultFrictionCallback;
}

void b3World_SetRestitutionCallback( b3WorldId worldId, b3RestitutionCallback* callback )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	world->restitutionCallback = callback != NULL ? callback : b3DefaultRestitutionCallback;
}

void b3World_SetWorkerCount( b3WorldId worldId, int count )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	int clampedCount = b3ClampInt( count, 1, B3_MAX_WORKERS );

	if ( clampedCount == world->workerCount )
	{
		return;
	}

	if ( world->enqueueTaskFcn == b3DefaultAddTaskFcn && clampedCount > 1 )
	{
		world->useScheduler = true;
		world->enqueueTaskFcn = b3SchedulerEnqueueTask;
		world->finishTaskFcn = b3SchedulerFinishTask;
	}

	b3DestroyWorkerContexts( world );
	world->workerCount = clampedCount;
	b3CreateWorkerContexts( world );

	if ( world->scheduler != NULL )
	{
		// The scheduler will be recreated on the next world step.
		b3DestroyScheduler( world->scheduler );
		world->scheduler = NULL;
		world->userTaskContext = NULL;
	}
}

int b3World_GetWorkerCount( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return 0;
	}

	return world->workerCount;
}

void b3World_StartRecording( b3WorldId worldId, b3Recording* recording )
{
	// Must be a step boundary, so refuse a locked world
	b3World* world = b3GetUnlockedWorldFromId( worldId );

	if ( world == NULL || recording == NULL || world->recording != NULL )
	{
		return;
	}

	b3StartRecordingIntoBuffer( world, recording );
}

void b3World_StopRecording( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	b3StopRecordingInternal( world );
}

static uint64_t b3GetWorldByteCount( b3World* world, bool log )
{
	uint64_t total = 0;

	// id pools
	int bodyIdBytes = b3GetIdBytes( &world->bodyIdPool );
	int solverSetIdBytes = b3GetIdBytes( &world->solverSetIdPool );
	int jointIdBytes = b3GetIdBytes( &world->jointIdPool );
	int contactIdBytes = b3GetIdBytes( &world->contactIdPool );
	int islandIdBytes = b3GetIdBytes( &world->islandIdPool );
	int shapeIdBytes = b3GetIdBytes( &world->shapeIdPool );
	total += (uint64_t)bodyIdBytes + solverSetIdBytes + jointIdBytes + contactIdBytes + islandIdBytes + shapeIdBytes;

	if ( log )
	{
		b3Log( "id pools" );
		b3Log( "body ids: %d", bodyIdBytes );
		b3Log( "solver set ids: %d", solverSetIdBytes );
		b3Log( "joint ids: %d", jointIdBytes );
		b3Log( "contact ids: %d", contactIdBytes );
		b3Log( "island ids: %d", islandIdBytes );
		b3Log( "shape ids: %d", shapeIdBytes );
	}

	// Islands own per-island body/contact/joint link arrays
	int islandLinkBytes = 0;
	for ( int i = 0; i < world->islands.count; ++i )
	{
		b3Island* island = world->islands.data + i;
		islandLinkBytes += b3Array_ByteCount( island->bodies );
		islandLinkBytes += b3Array_ByteCount( island->contacts );
		islandLinkBytes += b3Array_ByteCount( island->joints );
	}

	// world arrays
	int bodyArrayBytes = b3Array_ByteCount( world->bodies );
	int solverSetArrayBytes = b3Array_ByteCount( world->sleepingSets );
	int jointArrayBytes = b3Array_ByteCount( world->joints );
	int contactArrayBytes = b3Array_ByteCount( world->contacts );
	int islandArrayBytes = b3Array_ByteCount( world->islands );
	int shapeArrayBytes = b3Array_ByteCount( world->shapes );
	int sensorArrayBytes = b3Array_ByteCount( world->sensors );
	total += (uint64_t)bodyArrayBytes + solverSetArrayBytes + jointArrayBytes + contactArrayBytes + islandArrayBytes +
			 islandLinkBytes + shapeArrayBytes + sensorArrayBytes;

	if ( log )
	{
		b3Log( "world arrays" );
		b3Log( "bodies: %d", bodyArrayBytes );
		b3Log( "solver sets: %d", solverSetArrayBytes );
		b3Log( "joints: %d", jointArrayBytes );
		b3Log( "contacts: %d", contactArrayBytes );
		b3Log( "islands: %d", islandArrayBytes );
		b3Log( "island links: %d", islandLinkBytes );
		b3Log( "shapes: %d", shapeArrayBytes );
		b3Log( "sensors: %d", sensorArrayBytes );
	}

	// Sensors own overlap tracking arrays. The sensor array is dense.
	int sensorOverlapBytes = 0;
	for ( int i = 0; i < world->sensors.count; ++i )
	{
		b3Sensor* sensor = world->sensors.data + i;
		sensorOverlapBytes += b3Array_ByteCount( sensor->hits );
		sensorOverlapBytes += b3Array_ByteCount( sensor->overlaps1 );
		sensorOverlapBytes += b3Array_ByteCount( sensor->overlaps2 );
	}
	total += sensorOverlapBytes;

	if ( log )
	{
		b3Log( "owned arrays" );
		b3Log( "sensor overlaps: %d", sensorOverlapBytes );
	}

	// Shared hull database. The map owns a combined bucket and metadata allocation
	// plus the small map struct. Each stored key is an owned clone sized by byteCount.
	b3HullMap* hullDatabase = world->hullDatabase;
	int hullCount = (int)b3HullMap_size( hullDatabase );
	int hullBucketCount = (int)b3HullMap_bucket_count( hullDatabase );
	uint64_t hullMapBytes = b3HullMapByteCount( hullDatabase );
	uint64_t hullDataBytes = 0;
	for ( b3HullMap_itr itr = b3HullMap_first( hullDatabase ); b3HullMap_is_end( itr ) == false; itr = b3HullMap_next( itr ) )
	{
		hullDataBytes += itr.data->key->byteCount;
	}
	total += hullMapBytes + hullDataBytes;

	if ( log )
	{
		b3Log( "hulls" );
		b3Log( "database: %d (%d, %d)", (int)hullMapBytes, hullCount, hullBucketCount );
		b3Log( "hull data: %d", (int)hullDataBytes );
	}

	// broad-phase
	int staticTreeBytes = b3DynamicTree_GetByteCount( world->broadPhase.trees + b3_staticBody );
	int kinematicTreeBytes = b3DynamicTree_GetByteCount( world->broadPhase.trees + b3_kinematicBody );
	int dynamicTreeBytes = b3DynamicTree_GetByteCount( world->broadPhase.trees + b3_dynamicBody );
	b3HashSet* pairSet = &world->broadPhase.pairSet;
	int pairSetBytes = b3GetHashSetBytes( pairSet );
	total += (uint64_t)staticTreeBytes + kinematicTreeBytes + dynamicTreeBytes + pairSetBytes;

	if ( log )
	{
		b3Log( "broad-phase" );
		b3Log( "static tree: %d", staticTreeBytes );
		b3Log( "kinematic tree: %d", kinematicTreeBytes );
		b3Log( "dynamic tree: %d", dynamicTreeBytes );
		b3Log( "pairSet: %d (%d, %d)", pairSetBytes, pairSet->count, pairSet->capacity );
	}

	int stepContextBytes = (int)sizeof( b3StepContext );
	total += (uint64_t)stepContextBytes;

	if ( log )
	{
		b3Log( "step context: %d", stepContextBytes );
	}

	// Manifold block allocators, one per manifold point count
	int manifoldBlockBytes = 0;
	for ( int i = 0; i < B3_MAX_MANIFOLDS; ++i )
	{
		b3BlockAllocator* allocator = world->manifoldAllocators + i;
		manifoldBlockBytes += b3Array_ByteCount( allocator->blocks );
		manifoldBlockBytes += allocator->blocks.count * B3_BLOCK_SIZE * allocator->elementSize;
	}
	total += (uint64_t)manifoldBlockBytes;

	if ( log )
	{
		b3Log( "manifold allocators" );
		b3Log( "blocks: %d", manifoldBlockBytes );
	}

	// solver sets
	int bodySimCapacity = 0;
	int bodyStateCapacity = 0;
	int jointSimCapacity = 0;
	int contactIndexCapacity = 0;
	int islandSimCapacity = 0;
	int solverSetCapacity = b3GetSolverSetCount( world );
	for ( int i = 0; i < solverSetCapacity; ++i )
	{
		b3SolverSet* set = b3GetSolverSet( world, i );
		if ( set->setIndex == B3_NULL_INDEX )
		{
			continue;
		}

		bodySimCapacity += set->bodySims.capacity;
		bodyStateCapacity += set->bodyStates.capacity;
		jointSimCapacity += set->jointSims.capacity;
		contactIndexCapacity += set->contactIndices.capacity;
		islandSimCapacity += set->islandSims.capacity;
	}

	int setBodySimBytes = bodySimCapacity * (int)sizeof( b3BodySim );
	int setBodyStateBytes = bodyStateCapacity * (int)sizeof( b3BodyState );
	int setJointSimBytes = jointSimCapacity * (int)sizeof( b3JointSim );
	int setContactSimBytes = contactIndexCapacity * (int)sizeof( int );
	int setIslandSimBytes = islandSimCapacity * (int)sizeof( b3IslandSim );
	total += (uint64_t)setBodySimBytes + setBodyStateBytes + setJointSimBytes + setContactSimBytes + setIslandSimBytes;

	if ( log )
	{
		b3Log( "solver sets" );
		b3Log( "body sim: %d", setBodySimBytes );
		b3Log( "body state: %d", setBodyStateBytes );
		b3Log( "joint sim: %d", setJointSimBytes );
		b3Log( "contact sim: %d", setContactSimBytes );
		b3Log( "island sim: %d", setIslandSimBytes );
	}

	// constraint graph
	int bodyBitSetBytes = 0;
	int graphContactBytes = 0;
	int graphJointSimBytes = 0;
	for ( int i = 0; i < B3_GRAPH_COLOR_COUNT; ++i )
	{
		b3GraphColor* c = world->constraintGraph.colors + i;
		bodyBitSetBytes += b3GetBitSetBytes( &c->bodySet );
		graphContactBytes += b3Array_ByteCount( c->convexContacts ) + b3Array_ByteCount( c->contacts );
		graphJointSimBytes += b3Array_ByteCount( c->jointSims );
	}
	total += (uint64_t)bodyBitSetBytes + graphJointSimBytes + graphContactBytes;

	if ( log )
	{
		b3Log( "constraint graph" );
		b3Log( "body bit sets: %d", bodyBitSetBytes );
		b3Log( "joint sim: %d", graphJointSimBytes );
		b3Log( "contact sim: %d", graphContactBytes );
	}

	// Per worker task storage and its bit sets
	int taskContextBytes = b3Array_ByteCount( world->taskContexts );
	for ( int i = 0; i < world->taskContexts.count; ++i )
	{
		b3TaskContext* taskContext = world->taskContexts.data + i;
		taskContextBytes += b3Array_ByteCount( taskContext->sensorHits );
		taskContextBytes += b3Array_ByteCount( taskContext->pairKeys );
		taskContextBytes += b3GetBitSetBytes( &taskContext->contactStateBitSet );
		taskContextBytes += b3GetBitSetBytes( &taskContext->jointStateBitSet );
		taskContextBytes += b3GetBitSetBytes( &taskContext->hitEventBitSet );
		taskContextBytes += b3GetBitSetBytes( &taskContext->impulseEventBitSet );
		taskContextBytes += b3GetBitSetBytes( &taskContext->awakeIslandBitSet );
	}

	int sensorTaskContextBytes = b3Array_ByteCount( world->sensorTaskContexts );
	for ( int i = 0; i < world->sensorTaskContexts.count; ++i )
	{
		b3SensorTaskContext* taskContext = world->sensorTaskContexts.data + i;
		sensorTaskContextBytes += b3GetBitSetBytes( &taskContext->eventBits );
	}
	total += (uint64_t)taskContextBytes + sensorTaskContextBytes;

	if ( log )
	{
		b3Log( "task contexts" );
		b3Log( "worker: %d", taskContextBytes );
		b3Log( "sensor: %d", sensorTaskContextBytes );
	}

	// Double buffered event arrays
	int eventBytes = 0;
	eventBytes += b3Array_ByteCount( world->bodyMoveEvents );
	eventBytes += b3Array_ByteCount( world->sensorBeginEvents );
	eventBytes += b3Array_ByteCount( world->contactBeginEvents );
	eventBytes += b3Array_ByteCount( world->sensorEndEvents[0] );
	eventBytes += b3Array_ByteCount( world->sensorEndEvents[1] );
	eventBytes += b3Array_ByteCount( world->contactEndEvents[0] );
	eventBytes += b3Array_ByteCount( world->contactEndEvents[1] );
	eventBytes += b3Array_ByteCount( world->contactHitEvents );
	eventBytes += b3Array_ByteCount( world->contactImpulseEvents );
	eventBytes += b3Array_ByteCount( world->jointEvents );
	total += eventBytes;

	if ( log )
	{
		b3Log( "events: %d", eventBytes );
	}

	// Debug draw bit sets
	int debugBytes = 0;
	debugBytes += b3GetBitSetBytes( &world->debugBodySet );
	debugBytes += b3GetBitSetBytes( &world->debugJointSet );
	debugBytes += b3GetBitSetBytes( &world->debugContactSet );
	debugBytes += b3GetBitSetBytes( &world->debugIslandSet );
	total += debugBytes;

	if ( log )
	{
		b3Log( "debug draw: %d", debugBytes );
	}

	// stack allocator
	total += world->stack.capacity;

	if ( log )
	{
		b3Log( "stack allocator: %d", world->stack.capacity );
		b3Log( "total: %u KB", (uint32_t)( total / 1024 ) );
	}

	return total;
}

void b3World_DumpMemoryStats( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	b3GetWorldByteCount( world, true );
}

b3Counters b3World_GetCounters( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return (b3Counters){ 0 };
	}

	b3Counters s = { 0 };
	s.bodyCount = b3GetIdCount( &world->bodyIdPool );
	s.shapeCount = b3GetIdCount( &world->shapeIdPool );
	s.contactCount = b3GetIdCount( &world->contactIdPool );
	s.jointCount = b3GetIdCount( &world->jointIdPool );
	s.islandCount = b3GetIdCount( &world->islandIdPool );

	b3DynamicTree* staticTree = world->broadPhase.trees + b3_staticBody;
	s.staticTreeHeight = b3DynamicTree_GetHeight( staticTree );

	b3DynamicTree* dynamicTree = world->broadPhase.trees + b3_dynamicBody;
	b3DynamicTree* kinematicTree = world->broadPhase.trees + b3_kinematicBody;
	s.treeHeight = b3MaxInt( b3DynamicTree_GetHeight( dynamicTree ), b3DynamicTree_GetHeight( kinematicTree ) );

	s.satCallCount = world->satCallCount;
	s.satCacheHitCount = world->satCacheHitCount;
	memcpy( s.manifoldCounts, world->manifoldCounts, B3_MAX_MANIFOLDS * sizeof( int ) );
	s.stackUsed = world->stack.maxAllocation;
	s.byteCount = (int64_t)b3GetWorldByteCount( world, false );
	s.taskCount = world->stepContext->taskCount;
	s.enqueueCount = world->stepContext->enqueueCount;

	_Static_assert( B3_GRAPH_COLOR_COUNT == sizeof( s.colorCounts ) / sizeof( s.colorCounts[0] ), "colorCounts size mismatch" );

	s.awakeContactCount = 0;
	for ( int i = 0; i < B3_GRAPH_COLOR_COUNT; ++i )
	{
		b3GraphColor* color = world->constraintGraph.colors + i;
		int colorContactCount = color->convexContacts.count + color->contacts.count;
		s.colorCounts[i] = colorContactCount + color->jointSims.count;
		s.awakeContactCount += colorContactCount;
	}
	s.awakeContactCount += b3GetSolverSet( world, b3_awakeSet )->contactIndices.count;

	s.recycledContactCount = 0;
	s.arenaCapacity = 0;
	s.distanceIterations = 0;
	s.pushBackIterations = 0;
	s.rootIterations = 0;
	for ( int i = 0; i < world->workerCount; ++i )
	{
		s.recycledContactCount += world->taskContexts.data[i].recycledContactCount;

		s.distanceIterations = b3MaxInt( s.distanceIterations, world->taskContexts.data[i].distanceIterations );
		s.pushBackIterations = b3MaxInt( s.pushBackIterations, world->taskContexts.data[i].pushBackIterations );
		s.rootIterations = b3MaxInt( s.rootIterations, world->taskContexts.data[i].rootIterations );

		int peak = world->taskContexts.data[i].arena.shared->peakDemand;
		if ( peak > s.arenaCapacity )
		{
			s.arenaCapacity = peak;
		}
	}

	return s;
}

typedef struct WorldQueryContext
{
	b3World* world;
	b3OverlapResultFcn* fcn;
	b3QueryFilter filter;
	void* userContext;
} WorldQueryContext;

static bool TreeQueryCallback( int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );

	int shapeId = (int)userData;
	WorldQueryContext* worldContext = (WorldQueryContext*)context;
	b3World* world = worldContext->world;

	b3Shape* shape = b3Array_Get( world->shapes, shapeId );

	b3Filter shapeFilter = shape->filter;
	b3QueryFilter queryFilter = worldContext->filter;

	if ( b3ShouldQueryCollide( &shapeFilter, &queryFilter ) == false )
	{
		return true;
	}

	b3ShapeId id = { shapeId + 1, world->worldId, shape->generation };
	bool result = worldContext->fcn( id, worldContext->userContext );
	return result;
}

b3TreeStats b3World_OverlapAABB( b3WorldId worldId, b3AABB aabb, b3QueryFilter filter, b3OverlapResultFcn* fcn, void* context )
{
	b3TreeStats treeStats = { 0 };

	B3_CHECK_INPUT_RETURN( b3IsValidAABB( aabb ), treeStats );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return treeStats;
	}

	b3RecQueryWriter recWriter = { 0 };
	if ( world->recording != NULL )
	{
		b3RecQueryBegin( &recWriter, context, filter.id, filter.name );
		recWriter.userFcn.overlapFcn = fcn;
		b3RecW_WORLDID( &recWriter.buf, worldId );
		b3RecW_AABB( &recWriter.buf, aabb );
		b3RecW_QUERYFILTER( &recWriter.buf, filter );
		recWriter.countOffset = b3RecReserveU32( &recWriter.buf );
		fcn = b3RecOverlapTrampoline;
		context = &recWriter;
	}

	WorldQueryContext worldContext = { world, fcn, filter, context };

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3TreeStats treeResult =
			b3DynamicTree_Query( world->broadPhase.trees + i, aabb, filter.maskBits, false, TreeQueryCallback, &worldContext );

		treeStats.nodeVisits += treeResult.nodeVisits;
		treeStats.leafVisits += treeResult.leafVisits;
	}

	if ( world->recording != NULL )
	{
		b3RecPatchU32( &recWriter.buf, recWriter.countOffset, recWriter.hitCount );
		b3RecW_TREESTATS( &recWriter.buf, treeStats );
		b3RecQueryCommit( world->recording, b3_recOpQueryOverlapAABB, &recWriter );
	}

	return treeStats;
}

b3TreeStats b3World_OverlapAABB_Static( b3WorldId worldId, b3AABB aabb, b3QueryFilter filter, b3OverlapResultFcn* fcn,
										void* context )
{
	B3_CHECK_INPUT_RETURN( b3IsValidAABB( aabb ), (b3TreeStats){ 0 } );

	b3World* world = b3GetWorldFromId( worldId );

	WorldQueryContext worldContext = { world, fcn, filter, context };
	return b3DynamicTree_QueryRelaxed( world->broadPhase.trees + b3_staticBody, aabb, filter.maskBits, false,
									   TreeQueryCallback, &worldContext );
}

typedef struct WorldOverlapContext
{
	b3World* world;
	b3OverlapResultFcn* fcn;
	b3QueryFilter filter;
	b3ShapeProxy proxy;
	b3Pos origin;
	void* userContext;
} WorldOverlapContext;

static bool b3TreeOverlapCallback( int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );

	int shapeId = (int)userData;
	WorldOverlapContext* worldContext = (WorldOverlapContext*)context;
	b3World* world = worldContext->world;

	b3Shape* shape = b3Array_Get( world->shapes, shapeId );

	b3Filter shapeFilter = shape->filter;
	b3QueryFilter queryFilter = worldContext->filter;

	if ( b3ShouldQueryCollide( &shapeFilter, &queryFilter ) == false )
	{
		return true;
	}

	// Re-center on the query origin so the overlap test stays in float precision far from the origin
	b3Body* body = b3Array_Get( world->bodies, shape->bodyId );
	b3Transform transform = b3ToRelativeTransform( b3GetBodyTransformQuick( world, body ), worldContext->origin );

	bool overlapping = b3OverlapShape( shape, transform, &worldContext->proxy );
	if ( overlapping == false )
	{
		return true;
	}

	b3ShapeId id = { shape->id + 1, world->worldId, shape->generation };
	bool result = worldContext->fcn( id, worldContext->userContext );
	return result;
}

b3TreeStats b3World_OverlapShape( b3WorldId worldId, b3Pos origin, const b3ShapeProxy* proxy, b3QueryFilter filter,
								  b3OverlapResultFcn* fcn, void* context )
{
	b3TreeStats treeStats = { 0 };

	B3_CHECK_INPUT_RETURN( b3IsValidPosition( origin ), treeStats );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return treeStats;
	}

	b3RecQueryWriter recWriter = { 0 };
	if ( world->recording != NULL )
	{
		b3RecQueryBegin( &recWriter, context, filter.id, filter.name );
		recWriter.userFcn.overlapFcn = fcn;
		b3RecW_WORLDID( &recWriter.buf, worldId );
		b3RecW_POSITION( &recWriter.buf, origin );
		b3RecW_SHAPEPROXY( &recWriter.buf, *proxy );
		b3RecW_QUERYFILTER( &recWriter.buf, filter );
		recWriter.countOffset = b3RecReserveU32( &recWriter.buf );
		fcn = b3RecOverlapTrampoline;
		context = &recWriter;
	}

	// Bound the proxy in origin relative space then lift to a conservative world float box
	b3AABB aabb = b3OffsetAABB( b3MakeAABB( proxy->points, proxy->count, proxy->radius ), origin );
	WorldOverlapContext worldContext = {
		world, fcn, filter, *proxy, origin, context,
	};

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3TreeStats treeResult = b3DynamicTree_Query( world->broadPhase.trees + i, aabb, filter.maskBits, false,
													  b3TreeOverlapCallback, &worldContext );

		treeStats.nodeVisits += treeResult.nodeVisits;
		treeStats.leafVisits += treeResult.leafVisits;
	}

	if ( world->recording != NULL )
	{
		b3RecPatchU32( &recWriter.buf, recWriter.countOffset, recWriter.hitCount );
		b3RecW_TREESTATS( &recWriter.buf, treeStats );
		b3RecQueryCommit( world->recording, b3_recOpQueryOverlapShape, &recWriter );
	}

	return treeStats;
}

b3TreeStats b3World_OverlapShape_Static( b3WorldId worldId, b3Pos origin, const b3ShapeProxy* proxy,
										 b3QueryFilter filter, b3OverlapResultFcn* fcn, void* context )
{
	B3_CHECK_INPUT_RETURN( b3IsValidPosition( origin ), (b3TreeStats){ 0 } );

	b3World* world = b3GetWorldFromId( worldId );

	b3AABB aabb = b3OffsetAABB( b3MakeAABB( proxy->points, proxy->count, proxy->radius ), origin );
	WorldOverlapContext worldContext = {
		world, fcn, filter, *proxy, origin, context,
	};

	return b3DynamicTree_QueryRelaxed( world->broadPhase.trees + b3_staticBody, aabb, filter.maskBits, false,
									   b3TreeOverlapCallback, &worldContext );
}

typedef struct WorldMoverContext
{
	b3World* world;
	b3PlaneResultFcn* fcn;
	b3QueryFilter filter;
	b3Capsule mover;
	b3Pos origin;
	void* userContext;
} WorldMoverContext;

static bool TreeCollideCallback( int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );

	int shapeId = (int)userData;
	WorldMoverContext* worldContext = (WorldMoverContext*)context;
	b3World* world = worldContext->world;

	b3Shape* shape = b3Array_Get( world->shapes, shapeId );

	b3Filter shapeFilter = shape->filter;
	b3QueryFilter queryFilter = worldContext->filter;

	if ( b3ShouldQueryCollide( &shapeFilter, &queryFilter ) == false )
	{
		return true;
	}

	// Re-center on the query origin, the mover and the resulting planes are origin relative
	b3Body* body = b3Array_Get( world->bodies, shape->bodyId );
	b3WorldTransform bodyTransform = b3GetBodyTransformQuick( world, body );
	b3Transform transform = b3ToRelativeTransform( bodyTransform, worldContext->origin );

	b3PlaneResult buffer[64];
	int count = b3CollideMover( buffer, 64, shape, transform, &worldContext->mover );

	if ( count > 0 )
	{
		b3ShapeId id = { shape->id + 1, world->worldId, shape->generation };
		return worldContext->fcn( id, buffer, count, worldContext->userContext );
	}

	return true;
}

// It is tempting to use a shape proxy for the mover, but this makes handling deep overlap difficult and the generality may
// not be worth it.
void b3World_CollideMover( b3WorldId worldId, b3Pos origin, const b3Capsule* mover, b3QueryFilter filter, b3PlaneResultFcn* fcn,
						   void* context )
{
	B3_CHECK_INPUT( b3IsValidPosition( origin ) );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	b3RecQueryWriter recWriter = { 0 };
	if ( world->recording != NULL )
	{
		b3RecQueryBegin( &recWriter, context, filter.id, filter.name );
		recWriter.userFcn.planeFcn = fcn;
		b3RecW_WORLDID( &recWriter.buf, worldId );
		b3RecW_POSITION( &recWriter.buf, origin );
		b3RecW_CAPSULE( &recWriter.buf, *mover );
		b3RecW_QUERYFILTER( &recWriter.buf, filter );
		recWriter.countOffset = b3RecReserveU32( &recWriter.buf );
		fcn = b3RecPlaneTrampoline;
		context = &recWriter;
	}

	b3Vec3 r = { mover->radius, mover->radius, mover->radius };

	b3AABB relBox;
	relBox.lowerBound = b3Sub( b3Min( mover->center1, mover->center2 ), r );
	relBox.upperBound = b3Add( b3Max( mover->center1, mover->center2 ), r );
	b3AABB aabb = b3OffsetAABB( relBox, origin );

	WorldMoverContext worldContext = {
		world, fcn, filter, *mover, origin, context,
	};

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3DynamicTree_Query( world->broadPhase.trees + i, aabb, filter.maskBits, false, TreeCollideCallback, &worldContext );
	}

	if ( world->recording != NULL )
	{
		b3RecPatchU32( &recWriter.buf, recWriter.countOffset, recWriter.hitCount );
		b3RecQueryCommit( world->recording, b3_recOpQueryCollideMover, &recWriter );
	}
}

typedef struct WorldRayCastContext
{
	b3World* world;
	b3CastResultFcn* fcn;
	b3QueryFilter filter;
	float fraction;
	b3Pos origin;
	void* userContext;
} WorldRayCastContext;

static float RayCastCallback( const b3RayCastInput* input, int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );

	int shapeId = (int)userData;
	WorldRayCastContext* worldContext = (WorldRayCastContext*)context;
	b3World* world = worldContext->world;

	b3Shape* shape = b3Array_Get( world->shapes, shapeId );
	b3Filter shapeFilter = shape->filter;
	b3QueryFilter queryFilter = worldContext->filter;

	if ( b3ShouldQueryCollide( &shapeFilter, &queryFilter ) == false )
	{
		return input->maxFraction;
	}

	b3Body* body = b3Array_Get( world->bodies, shape->bodyId );
	b3WorldTransform bodyTransform = b3GetBodyTransformQuick( world, body );
	b3Transform transform = b3ToRelativeTransform( bodyTransform, worldContext->origin );

	b3RayCastInput localInput = *input;
	localInput.origin = b3Vec3_zero;
	b3CastOutput output = b3RayCastShape( shape, transform, &localInput );

	if ( output.hit )
	{
		B3_ASSERT( output.fraction <= input->maxFraction );

		b3ShapeId id = { shapeId + 1, world->worldId, shape->generation };
		b3Pos point = b3OffsetPos( worldContext->origin, output.point );
		int materialIndex = b3ClampInt( output.materialIndex, 0, shape->materialCount - 1 );
		uint64_t userMaterialId = b3GetShapeMaterials( shape )[materialIndex].userMaterialId;

		int triangleIndex = output.triangleIndex;
		int childIndex = output.childIndex;
		float fraction = worldContext->fcn( id, point, output.normal, output.fraction, userMaterialId, triangleIndex, childIndex,
											worldContext->userContext );

		// The user may return -1 to skip this shape
		if ( 0.0f <= fraction && fraction <= 1.0f )
		{
			worldContext->fraction = fraction;
		}

		return fraction;
	}

	return input->maxFraction;
}

b3TreeStats b3World_CastRay( b3WorldId worldId, b3Pos origin, b3Vec3 translation, b3QueryFilter filter, b3CastResultFcn* fcn,
							 void* context )
{
	b3TreeStats treeStats = { 0 };

	B3_CHECK_INPUT_RETURN( b3IsValidPosition( origin ), treeStats );
	B3_CHECK_INPUT_RETURN( b3IsValidVec3( translation ), treeStats );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return treeStats;
	}

	b3RecQueryWriter recWriter = { 0 };
	if ( world->recording != NULL )
	{
		b3RecQueryBegin( &recWriter, context, filter.id, filter.name );
		recWriter.userFcn.castFcn = fcn;
		b3RecW_WORLDID( &recWriter.buf, worldId );
		b3RecW_POSITION( &recWriter.buf, origin );
		b3RecW_VEC3( &recWriter.buf, translation );
		b3RecW_QUERYFILTER( &recWriter.buf, filter );
		recWriter.countOffset = b3RecReserveU32( &recWriter.buf );
		fcn = b3RecCastTrampoline;
		context = &recWriter;
	}

	// The tree traverses in float relative to the world origin. Each shape is then re-differenced at
	// full precision against the origin, so a hit stays accurate far from the origin.
	b3RayCastInput input = { b3ToVec3( origin ), translation, 1.0f };

	WorldRayCastContext worldContext = { world, fcn, filter, 1.0f, origin, context };

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3TreeStats treeResult =
			b3DynamicTree_RayCast( world->broadPhase.trees + i, &input, filter.maskBits, false, RayCastCallback, &worldContext );
		treeStats.nodeVisits += treeResult.nodeVisits;
		treeStats.leafVisits += treeResult.leafVisits;

		if ( worldContext.fraction == 0.0f )
		{
			break;
		}

		input.maxFraction = worldContext.fraction;
	}

	if ( world->recording != NULL )
	{
		b3RecPatchU32( &recWriter.buf, recWriter.countOffset, recWriter.hitCount );
		b3RecW_TREESTATS( &recWriter.buf, treeStats );
		b3RecQueryCommit( world->recording, b3_recOpQueryCastRay, &recWriter );
	}

	return treeStats;
}

b3TreeStats b3World_CastRay_Static( b3WorldId worldId, b3Pos origin, b3Vec3 translation, b3QueryFilter filter,
									b3CastResultFcn* fcn, void* context )
{
	B3_CHECK_INPUT_RETURN( b3IsValidPosition( origin ), (b3TreeStats){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidVec3( translation ), (b3TreeStats){ 0 } );

	b3World* world = b3GetWorldFromId( worldId );

	b3RayCastInput input = { b3ToVec3( origin ), translation, 1.0f };
	WorldRayCastContext worldContext = { world, fcn, filter, 1.0f, origin, context };

	return b3DynamicTree_RayCastRelaxed( world->broadPhase.trees + b3_staticBody, &input, filter.maskBits, false,
										 RayCastCallback, &worldContext );
}

// This callback finds the closest hit. This is the most common callback used in games.
static float b3RayCastClosestFcn( b3ShapeId shapeId, b3Pos point, b3Vec3 normal, float fraction, uint64_t userMaterialId,
								  int triangleIndex, int childIndex, void* context )
{
	// Ignore initial overlap
	if ( fraction == 0.0f )
	{
		return -1.0f;
	}

	b3RayResult* rayResult = (b3RayResult*)context;
	rayResult->shapeId = shapeId;
	rayResult->point = point;
	rayResult->normal = normal;
	rayResult->fraction = fraction;
	rayResult->userMaterialId = userMaterialId;
	rayResult->triangleIndex = triangleIndex;
	rayResult->childIndex = childIndex;
	rayResult->hit = true;
	return fraction;
}

b3RayResult b3World_CastRayClosest( b3WorldId worldId, b3Pos origin, b3Vec3 translation, b3QueryFilter filter )
{
	b3RayResult result = { 0 };

	B3_CHECK_INPUT_RETURN( b3IsValidPosition( origin ), result );
	B3_CHECK_INPUT_RETURN( b3IsValidVec3( translation ), result );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return result;
	}

	// The tree traverses in float relative to the world origin. Each shape is then re-differenced at
	// full precision against its body, so a hit stays accurate far from the origin.
	b3RayCastInput input = { b3ToVec3( origin ), translation, 1.0f };
	WorldRayCastContext worldContext = {
		.world = world,
		.fcn = b3RayCastClosestFcn,
		.filter = filter,
		.fraction = 1.0f,
		.origin = origin,
		.userContext = &result,
	};

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3TreeStats treeResult =
			b3DynamicTree_RayCast( world->broadPhase.trees + i, &input, filter.maskBits, false, RayCastCallback, &worldContext );
		result.nodeVisits += treeResult.nodeVisits;
		result.leafVisits += treeResult.leafVisits;

		if ( worldContext.fraction == 0.0f )
		{
			break;
		}

		input.maxFraction = worldContext.fraction;
	}

	// Closed query, no user callback: record the inputs and the single result for the replay compare.
	if ( world->recording != NULL )
	{
		b3RecQueryWriter recWriter = { 0 };
		b3RecQueryBegin( &recWriter, NULL, filter.id, filter.name );
		b3RecW_WORLDID( &recWriter.buf, worldId );
		b3RecW_POSITION( &recWriter.buf, origin );
		b3RecW_VEC3( &recWriter.buf, translation );
		b3RecW_QUERYFILTER( &recWriter.buf, filter );
		b3RecW_RAYRESULT( &recWriter.buf, result );
		b3RecQueryCommit( world->recording, b3_recOpQueryCastRayClosest, &recWriter );
	}

	return result;
}

typedef struct WorldShapeCastContext
{
	b3World* world;
	b3CastResultFcn* fcn;
	b3QueryFilter filter;
	float fraction;
	b3Pos origin;
	// origin relative input
	b3ShapeCastInput input;
	void* userContext;
} WorldShapeCastContext;

static float b3ShapeCastCallback( const b3BoxCastInput* input, int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );

	int shapeId = (int)userData;
	WorldShapeCastContext* worldContext = (WorldShapeCastContext*)context;
	b3World* world = worldContext->world;

	b3Shape* shape = b3Array_Get( world->shapes, shapeId );
	b3Filter shapeFilter = shape->filter;
	b3QueryFilter queryFilter = worldContext->filter;

	if ( b3ShouldQueryCollide( &shapeFilter, &queryFilter ) == false )
	{
		return input->maxFraction;
	}

	// Rebuild from the origin relative input, taking only the advancing fraction from the tree.
	// The tree box is world float and would lose the cast far from the origin.
	b3ShapeCastInput localInput = worldContext->input;
	localInput.maxFraction = input->maxFraction;

	// Re-center on the query origin so the per-shape cast stays in float precision far from the origin
	b3Body* body = b3Array_Get( world->bodies, shape->bodyId );
	b3Transform transform = b3ToRelativeTransform( b3GetBodyTransformQuick( world, body ), worldContext->origin );

	b3CastOutput output = b3ShapeCastShape( shape, transform, &localInput );

	if ( output.hit )
	{
		b3ShapeId id = { shapeId + 1, world->worldId, shape->generation };
		int materialIndex = b3ClampInt( output.materialIndex, 0, shape->materialCount - 1 );
		uint64_t userMaterialId = b3GetShapeMaterials( shape )[materialIndex].userMaterialId;

		int triangleIndex = output.triangleIndex;
		int childIndex = output.childIndex;
		float fraction = worldContext->fcn( id, b3OffsetPos( worldContext->origin, output.point ), output.normal, output.fraction,
											userMaterialId, triangleIndex, childIndex, worldContext->userContext );

		// The user may return -1 to skip this shape
		if ( 0.0f <= fraction && fraction <= 1.0f )
		{
			worldContext->fraction = fraction;
		}

		return fraction;
	}

	return input->maxFraction;
}

b3TreeStats b3World_CastShape( b3WorldId worldId, b3Pos origin, const b3ShapeProxy* proxy, b3Vec3 translation,
							   b3QueryFilter filter, b3CastResultFcn* fcn, void* context )
{
	b3TreeStats treeStats = { 0 };

	B3_CHECK_INPUT_RETURN( b3IsValidPosition( origin ), treeStats );
	B3_CHECK_INPUT_RETURN( b3IsValidVec3( translation ), treeStats );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return treeStats;
	}

	b3RecQueryWriter recWriter = { 0 };
	if ( world->recording != NULL )
	{
		b3RecQueryBegin( &recWriter, context, filter.id, filter.name );
		recWriter.userFcn.castFcn = fcn;
		b3RecW_WORLDID( &recWriter.buf, worldId );
		b3RecW_POSITION( &recWriter.buf, origin );
		b3RecW_SHAPEPROXY( &recWriter.buf, *proxy );
		b3RecW_VEC3( &recWriter.buf, translation );
		b3RecW_QUERYFILTER( &recWriter.buf, filter );
		recWriter.countOffset = b3RecReserveU32( &recWriter.buf );
		fcn = b3RecCastTrampoline;
		context = &recWriter;
	}

	WorldShapeCastContext worldContext = { 0 };
	worldContext.world = world;
	worldContext.fcn = fcn;
	worldContext.filter = filter;
	worldContext.fraction = 1.0f;
	worldContext.origin = origin;
	worldContext.input.proxy = *proxy;
	worldContext.input.translation = translation;
	worldContext.input.maxFraction = 1.0f;
	worldContext.input.canEncroach = false;
	worldContext.userContext = context;

	// Bound the proxy in origin relative space then lift to a conservative world float box. The tree
	// node boxes use the same directed rounding, so the swept box never clips a shape far from the
	// origin. Per shape casts re-difference at full precision against the carried origin.
	b3AABB localBox = b3MakeAABB( proxy->points, proxy->count, proxy->radius );
	b3BoxCastInput treeInput = { b3OffsetAABB( localBox, origin ), translation, 1.0f };

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3TreeStats treeResult = b3DynamicTree_BoxCast( world->broadPhase.trees + i, &treeInput, filter.maskBits, false,
														b3ShapeCastCallback, &worldContext );
		treeStats.nodeVisits += treeResult.nodeVisits;
		treeStats.leafVisits += treeResult.leafVisits;

		if ( worldContext.fraction == 0.0f )
		{
			break;
		}

		treeInput.maxFraction = worldContext.fraction;
	}

	if ( world->recording != NULL )
	{
		b3RecPatchU32( &recWriter.buf, recWriter.countOffset, recWriter.hitCount );
		b3RecW_TREESTATS( &recWriter.buf, treeStats );
		b3RecQueryCommit( world->recording, b3_recOpQueryCastShape, &recWriter );
	}

	return treeStats;
}

b3TreeStats b3World_CastShape_Static( b3WorldId worldId, b3Pos origin, const b3ShapeProxy* proxy, b3Vec3 translation,
									  b3QueryFilter filter, b3CastResultFcn* fcn, void* context )
{
	B3_CHECK_INPUT_RETURN( b3IsValidPosition( origin ), (b3TreeStats){ 0 } );
	B3_CHECK_INPUT_RETURN( b3IsValidVec3( translation ), (b3TreeStats){ 0 } );

	b3World* world = b3GetWorldFromId( worldId );

	WorldShapeCastContext worldContext = { 0 };
	worldContext.world = world;
	worldContext.fcn = fcn;
	worldContext.filter = filter;
	worldContext.fraction = 1.0f;
	worldContext.origin = origin;
	worldContext.input.proxy = *proxy;
	worldContext.input.translation = translation;
	worldContext.input.maxFraction = 1.0f;
	worldContext.input.canEncroach = false;
	worldContext.userContext = context;

	b3AABB localBox = b3MakeAABB( proxy->points, proxy->count, proxy->radius );
	b3BoxCastInput treeInput = { b3OffsetAABB( localBox, origin ), translation, 1.0f };

	return b3DynamicTree_BoxCastRelaxed( world->broadPhase.trees + b3_staticBody, &treeInput, filter.maskBits, false,
										 b3ShapeCastCallback, &worldContext );
}

typedef struct WorldMoverCastContext
{
	b3World* world;
	b3MoverFilterFcn* fcn;
	b3QueryFilter filter;
	float fraction;
	b3Pos origin;
	// origin relative input
	b3ShapeCastInput input;
	void* userContext;
} WorldMoverCastContext;

static float MoverCastCallback( const b3BoxCastInput* input, int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );

	int shapeId = (int)userData;
	WorldMoverCastContext* worldContext = (WorldMoverCastContext*)context;
	b3World* world = worldContext->world;

	b3Shape* shape = b3Array_Get( world->shapes, shapeId );
	b3Filter shapeFilter = shape->filter;
	b3QueryFilter queryFilter = worldContext->filter;

	if ( b3ShouldQueryCollide( &shapeFilter, &queryFilter ) == false )
	{
		return worldContext->fraction;
	}

	if ( worldContext->fcn != NULL )
	{
		b3ShapeId id = { shapeId + 1, world->worldId, shape->generation };
		bool shouldCollide = worldContext->fcn( id, worldContext->userContext );
		if ( shouldCollide == false )
		{
			return worldContext->fraction;
		}
	}

	// Rebuild from the origin relative input, taking only the advancing fraction from the tree
	b3ShapeCastInput localInput = worldContext->input;
	localInput.maxFraction = input->maxFraction;

	// Re-center on the query origin so the per-shape cast stays in float precision far from the origin
	b3Body* body = b3Array_Get( world->bodies, shape->bodyId );
	b3Transform transform = b3ToRelativeTransform( b3GetBodyTransformQuick( world, body ), worldContext->origin );

	b3CastOutput output = b3ShapeCastShape( shape, transform, &localInput );
	if ( output.fraction == 0.0f )
	{
		// Ignore overlapping shapes
		return worldContext->fraction;
	}

	worldContext->fraction = output.fraction;
	return output.fraction;
}

float b3World_CastMover( b3WorldId worldId, b3Pos origin, const b3Capsule* mover, b3Vec3 translation, b3QueryFilter filter,
						 b3MoverFilterFcn* fcn, void* context )
{
	B3_CHECK_INPUT_RETURN( b3IsValidPosition( origin ), 1.0f );
	B3_CHECK_INPUT_RETURN( b3IsValidVec3( translation ), 1.0f );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return 1.0f;
	}

	// The mover filter is a per-shape bool(shapeId, ctx) decision, the same shape as an overlap
	// callback, so the overlap trampoline captures it. Installing it even when the user passed no
	// filter records an accept-all stream that replays identically.
	b3RecQueryWriter recWriter = { 0 };
	if ( world->recording != NULL )
	{
		b3RecQueryBegin( &recWriter, context, filter.id, filter.name );
		recWriter.userFcn.moverFilterFcn = fcn;
		b3RecW_WORLDID( &recWriter.buf, worldId );
		b3RecW_POSITION( &recWriter.buf, origin );
		b3RecW_CAPSULE( &recWriter.buf, *mover );
		b3RecW_VEC3( &recWriter.buf, translation );
		b3RecW_QUERYFILTER( &recWriter.buf, filter );
		recWriter.countOffset = b3RecReserveU32( &recWriter.buf );
		fcn = b3RecOverlapTrampoline;
		context = &recWriter;
	}

	WorldMoverCastContext worldContext = {
		.world = world,
		.fcn = fcn,
		.filter = filter,
		.fraction = 1.0f,
		.origin = origin,
		.userContext = context,
	};
	worldContext.input.proxy = (b3ShapeProxy){ &mover->center1, 2, mover->radius };
	worldContext.input.translation = translation;
	worldContext.input.maxFraction = 1.0f;
	worldContext.input.canEncroach = mover->radius > 0.0f;

	// Bound the capsule in origin relative space then lift to a conservative world float box
	b3Vec3 centers[2] = { mover->center1, mover->center2 };
	b3BoxCastInput treeInput = { b3OffsetAABB( b3MakeAABB( centers, 2, mover->radius ), origin ), translation, 1.0f };

	for ( int i = 0; i < b3_bodyTypeCount; ++i )
	{
		b3DynamicTree_BoxCast( world->broadPhase.trees + i, &treeInput, filter.maskBits, false, MoverCastCallback,
							   &worldContext );

		if ( worldContext.fraction == 0.0f )
		{
			break;
		}

		treeInput.maxFraction = worldContext.fraction;
	}

	if ( world->recording != NULL )
	{
		// The mover filter type aliases the overlap trampoline, so the user fcn lands in the same
		// union slot. Backpatch the accept count, then record the returned fraction as the tail.
		b3RecPatchU32( &recWriter.buf, recWriter.countOffset, recWriter.hitCount );
		b3RecW_F32( &recWriter.buf, worldContext.fraction );
		b3RecQueryCommit( world->recording, b3_recOpQueryCastMover, &recWriter );
	}

	return worldContext.fraction;
}

void b3World_SetCustomFilterCallback( b3WorldId worldId, b3CustomFilterFcn* fcn, void* context )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}
	world->customFilterFcn = fcn;
	world->customFilterContext = context;
}

void b3World_SetPreSolveCallback( b3WorldId worldId, b3PreSolveFcn* fcn, void* context )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}
	world->preSolveFcn = fcn;
	world->preSolveContext = context;
}

void b3World_SetGravity( b3WorldId worldId, b3Vec3 gravity )
{
	B3_CHECK_INPUT( b3IsValidVec3( gravity ) );

	b3World* world = b3GetWorldFromId( worldId );

	B3_REC( world, WorldSetGravity, worldId, gravity );

	world->gravity = gravity;
}

b3Vec3 b3World_GetGravity( b3WorldId worldId )
{
	b3World* world = b3GetWorldFromId( worldId );
	return world->gravity;
}

typedef struct ExplosionContext
{
	b3World* world;
	b3Pos position;
	float radius;
	float falloff;
	float impulsePerArea;
} ExplosionContext;

static bool ExplosionCallback( int proxyId, uint64_t userData, void* context )
{
	B3_UNUSED( proxyId );

	int shapeId = (int)userData;
	ExplosionContext* explosionContext = (ExplosionContext*)context;
	b3World* world = explosionContext->world;

	b3Shape* shape = b3Array_Get( world->shapes, shapeId );
	if ( shape->explosionScale == 0.0f )
	{
		return true;
	}

	b3Body* body = b3Array_Get( world->bodies, shape->bodyId );
	B3_ASSERT( body->type == b3_dynamicBody );

	b3WorldTransform xf = b3GetBodyTransformQuick( world, body );

	// Re-center the explosion into the shape local frame so distance and direction stay precise
	// far from the origin. Everything below runs in that near-origin frame.
	b3Vec3 localPosition = b3InvTransformWorldPoint( xf, explosionContext->position );

	b3DistanceInput input;
	input.proxyA = b3MakeShapeProxy( shape );
	input.proxyB = (b3ShapeProxy){ &localPosition, 1, 0.0f };
	input.transform = b3Transform_identity;
	input.useRadii = true;

	b3SimplexCache cache = { 0 };
	b3DistanceOutput output = b3ShapeDistance( &input, &cache, NULL, 0 );

	float radius = explosionContext->radius;
	float falloff = explosionContext->falloff;
	if ( output.distance > radius + falloff )
	{
		return true;
	}

	b3WakeBody( world, body );

	if ( body->setIndex != b3_awakeSet )
	{
		return true;
	}

	// Witness point is already in the body local query frame
	b3Vec3 closestPoint = output.pointA;
	if ( output.distance == 0.0f )
	{
		closestPoint = b3GetShapeCentroid( shape );
	}

	b3Vec3 direction = b3Sub( closestPoint, localPosition );
	if ( b3LengthSquared( direction ) > 100.0f * FLT_EPSILON * FLT_EPSILON )
	{
		direction = b3Normalize( direction );
	}
	else
	{
		direction = (b3Vec3){ 1.0f, 0.0f, 0.0f };
	}

	float area = b3GetShapeProjectedArea( shape, direction );
	float scale = 1.0f;
	if ( output.distance > radius && falloff > 0.0f )
	{
		scale = b3ClampFloat( ( radius + falloff - output.distance ) / falloff, 0.0f, 1.0f );
	}

	float magnitude = explosionContext->impulsePerArea * area * scale * shape->explosionScale;
	b3Vec3 impulse = b3MulSV( magnitude, b3RotateVector( xf.q, direction ) );

	int localIndex = body->localIndex;
	b3SolverSet* set = b3GetSolverSet( world, b3_awakeSet );
	b3BodyState* state = b3Array_Get( set->bodyStates, localIndex );
	b3BodySim* bodySim = b3Array_Get( set->bodySims, localIndex );
	state->linearVelocity = b3MulAdd( state->linearVelocity, bodySim->invMass, impulse );

	// Lever arm from the center of mass to the closest point, rotated to world
	b3Vec3 r = b3RotateVector( xf.q, b3Sub( closestPoint, bodySim->localCenter ) );
	state->angularVelocity = b3Add( state->angularVelocity, b3MulMV( bodySim->invInertiaWorld, b3Cross( r, impulse ) ) );

	return true;
}

void b3World_Explode( b3WorldId worldId, const b3ExplosionDef* explosionDef )
{
	uint64_t maskBits = explosionDef->maskBits;
	b3Pos position = explosionDef->position;
	float radius = explosionDef->radius;
	float falloff = explosionDef->falloff;
	float impulsePerArea = explosionDef->impulsePerArea;

	B3_CHECK_INPUT( b3IsValidPosition( position ) );
	B3_CHECK_INPUT( b3IsValidFloat( radius ) && radius >= 0.0f );
	B3_CHECK_INPUT( b3IsValidFloat( falloff ) && falloff >= 0.0f );
	B3_CHECK_INPUT( b3IsValidFloat( impulsePerArea ) );

	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldExplode, worldId, *explosionDef );

	// Locked due to waking
	world->locked = true;

	struct ExplosionContext explosionContext = { world, position, radius, falloff, impulsePerArea };

	// The broad-phase tree is float, so translate a local query box out to world with outward rounding
	float extent = radius + falloff;
	b3AABB localBox = { { -extent, -extent, -extent }, { extent, extent, extent } };
	b3AABB aabb = b3OffsetAABB( localBox, position );

	b3DynamicTree_Query( world->broadPhase.trees + b3_dynamicBody, aabb, maskBits, false, ExplosionCallback, &explosionContext );

	world->locked = false;
}

void b3World_RebuildStaticTree( b3WorldId worldId )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldRebuildStaticTree, worldId );

	b3DynamicTree* staticTree = world->broadPhase.trees + b3_staticBody;
	b3DynamicTree_Rebuild( staticTree, true );
}

void b3World_EnableSpeculative( b3WorldId worldId, bool flag )
{
	b3World* world = b3GetUnlockedWorldFromId( worldId );
	if ( world == NULL )
	{
		return;
	}

	B3_REC( world, WorldEnableSpeculative, worldId, flag );

	world->enableSpeculative = flag;
}

#if B3_ENABLE_VALIDATION
// This validates island graph connectivity for each body
void b3ValidateConnectivity( b3World* world )
{
	b3Body* bodies = world->bodies.data;
	int bodyCapacity = world->bodies.count;

	for ( int bodyIndex = 0; bodyIndex < bodyCapacity; ++bodyIndex )
	{
		b3Body* body = bodies + bodyIndex;
		if ( body->id == B3_NULL_INDEX )
		{
			b3ValidateFreeId( &world->bodyIdPool, bodyIndex );
			continue;
		}

		B3_ASSERT( bodyIndex == body->id );

		// Need to get the root island because islands are not merged until the next time step
		int bodyIslandId = body->islandId;
		int bodySetIndex = body->setIndex;

		int contactKey = body->headContactKey;
		while ( contactKey != B3_NULL_INDEX )
		{
			int contactId = contactKey >> 1;
			int edgeIndex = contactKey & 1;

			b3Contact* contact = b3Array_Get( world->contacts, contactId );

			bool touching = ( contact->flags & b3_contactTouchingFlag ) != 0;
			if ( touching )
			{
				if ( bodySetIndex != b3_staticSet )
				{
					int contactIslandId = contact->islandId;
					B3_ASSERT( contactIslandId == bodyIslandId );
				}
			}
			else
			{
				B3_ASSERT( contact->islandId == B3_NULL_INDEX );
			}

			contactKey = contact->edges[edgeIndex].nextKey;
		}

		int jointKey = body->headJointKey;
		while ( jointKey != B3_NULL_INDEX )
		{
			int jointId = jointKey >> 1;
			int edgeIndex = jointKey & 1;

			b3Joint* joint = b3Array_Get( world->joints, jointId );

			int otherEdgeIndex = edgeIndex ^ 1;

			b3Body* otherBody = b3Array_Get( world->bodies, joint->edges[otherEdgeIndex].bodyId );

			if ( bodySetIndex == b3_disabledSet || otherBody->setIndex == b3_disabledSet )
			{
				B3_ASSERT( joint->islandId == B3_NULL_INDEX );
			}
			else if ( bodySetIndex == b3_staticSet )
			{
				// Intentional nesting
				if ( otherBody->setIndex == b3_staticSet )
				{
					B3_ASSERT( joint->islandId == B3_NULL_INDEX );
				}
			}
			else if ( body->type != b3_dynamicBody && otherBody->type != b3_dynamicBody )
			{
				B3_ASSERT( joint->islandId == B3_NULL_INDEX );
			}
			else
			{
				int jointIslandId = joint->islandId;
				B3_ASSERT( jointIslandId == bodyIslandId );
			}

			jointKey = joint->edges[edgeIndex].nextKey;
		}
	}
}

// Validates solver sets, but not island connectivity
void b3ValidateSolverSets( b3World* world )
{
	B3_ASSERT( b3GetIdCapacity( &world->bodyIdPool ) == world->bodies.count );
	B3_ASSERT( b3GetIdCapacity( &world->contactIdPool ) == world->contacts.count );
	B3_ASSERT( b3GetIdCapacity( &world->jointIdPool ) == world->joints.count );
	B3_ASSERT( b3GetIdCapacity( &world->islandIdPool ) == world->islands.count );
	B3_ASSERT( b3GetIdCapacity( &world->solverSetIdPool ) == b3GetSolverSetCount( world ) );

	// Ensure the encoded body sim indices are correct.
	for ( int contactIndex = 0; contactIndex < world->contacts.count; ++contactIndex )
	{
		b3Contact* contact = world->contacts.data + contactIndex;
		if ( contact->contactId == B3_NULL_INDEX )
		{
			continue;
		}

		b3Body* bodyA = b3Array_Get( world->bodies, contact->edges[0].bodyId );
		b3Body* bodyB = b3Array_Get( world->bodies, contact->edges[1].bodyId );
		B3_ASSERT( contact->encodedBodySimA == b3EncodeBodySimIndex( bodyA ) );
		B3_ASSERT( contact->encodedBodySimB == b3EncodeBodySimIndex( bodyB ) );
	}

	int activeSetCount = 0;
	int totalBodyCount = 0;
	int totalJointCount = 0;
	int totalContactCount = 0;
	int totalIslandCount = 0;

	// Validate all solver sets
	int setCount = b3GetSolverSetCount( world );
	for ( int setIndex = 0; setIndex < setCount; ++setIndex )
	{
		b3SolverSet* set = b3GetSolverSet( world, setIndex );
		if ( set->setIndex != B3_NULL_INDEX )
		{
			activeSetCount += 1;

			if ( setIndex == b3_staticSet )
			{
				B3_ASSERT( set->contactIndices.count == 0 );
				B3_ASSERT( set->islandSims.count == 0 );
				B3_ASSERT( set->bodyStates.count == 0 );
			}
			else if ( setIndex == b3_disabledSet )
			{
				B3_ASSERT( set->islandSims.count == 0 );
				B3_ASSERT( set->bodyStates.count == 0 );
			}
			else if ( setIndex == b3_awakeSet )
			{
				B3_ASSERT( set->bodySims.count == set->bodyStates.count );
				B3_ASSERT( set->jointSims.count == 0 );
			}
			else
			{
				B3_ASSERT( set->bodyStates.count == 0 );
			}

			// Validate bodies
			{
				b3Body* bodies = world->bodies.data;
				B3_ASSERT( set->bodySims.count >= 0 );
				totalBodyCount += set->bodySims.count;
				for ( int i = 0; i < set->bodySims.count; ++i )
				{
					b3BodySim* bodySim = set->bodySims.data + i;

					int bodyId = bodySim->bodyId;
					B3_ASSERT( 0 <= bodyId && bodyId < world->bodies.count );
					b3Body* body = bodies + bodyId;
					B3_ASSERT( body->setIndex == setIndex );
					B3_ASSERT( body->localIndex == i );

					uint32_t syncedFlags = body->flags & ~( b3_isFast | b3_bodyTransientFlags );
					B3_ASSERT( ( bodySim->flags & syncedFlags ) == syncedFlags );

					b3BodyState* bodyState = b3GetBodyState( world, body );
					if ( bodyState != NULL )
					{
						B3_ASSERT( ( bodyState->flags & syncedFlags ) == syncedFlags );
					}

					if ( body->type == b3_dynamicBody )
					{
						B3_ASSERT( body->flags & b3_dynamicFlag );
					}

					if ( setIndex == b3_disabledSet )
					{
						B3_ASSERT( body->headContactKey == B3_NULL_INDEX );
					}

					// Validate body shapes
					int prevShapeId = B3_NULL_INDEX;
					int shapeId = body->headShapeId;
					while ( shapeId != B3_NULL_INDEX )
					{
						b3Shape* shape = b3Array_Get( world->shapes, shapeId );
						B3_ASSERT( shape->id == shapeId );
						B3_ASSERT( shape->prevShapeId == prevShapeId );

						if ( setIndex == b3_disabledSet )
						{
							B3_ASSERT( shape->proxyKey == B3_NULL_INDEX );
						}
						else if ( setIndex == b3_staticSet )
						{
							B3_ASSERT( B3_PROXY_TYPE( shape->proxyKey ) == b3_staticBody );
						}
						else
						{
							b3BodyType proxyType = B3_PROXY_TYPE( shape->proxyKey );
							B3_ASSERT( proxyType == b3_kinematicBody || proxyType == b3_dynamicBody );
						}

						prevShapeId = shapeId;
						shapeId = shape->nextShapeId;
					}

					// Validate body contacts
					int contactKey = body->headContactKey;
					while ( contactKey != B3_NULL_INDEX )
					{
						int contactId = contactKey >> 1;
						int edgeIndex = contactKey & 1;

						b3Contact* contact = b3Array_Get( world->contacts, contactId );
						B3_ASSERT( contact->setIndex != b3_staticSet );
						B3_ASSERT( contact->edges[0].bodyId == bodyId || contact->edges[1].bodyId == bodyId );
						contactKey = contact->edges[edgeIndex].nextKey;
					}

					// Validate body joints
					int jointKey = body->headJointKey;
					while ( jointKey != B3_NULL_INDEX )
					{
						int jointId = jointKey >> 1;
						int edgeIndex = jointKey & 1;

						b3Joint* joint = b3Array_Get( world->joints, jointId );

						int otherEdgeIndex = edgeIndex ^ 1;

						b3Body* otherBody = b3Array_Get( world->bodies, joint->edges[otherEdgeIndex].bodyId );

						if ( setIndex == b3_disabledSet || otherBody->setIndex == b3_disabledSet )
						{
							B3_ASSERT( joint->setIndex == b3_disabledSet );
						}
						else if ( setIndex == b3_staticSet && otherBody->setIndex == b3_staticSet )
						{
							B3_ASSERT( joint->setIndex == b3_staticSet );
						}
						else if ( body->type != b3_dynamicBody && otherBody->type != b3_dynamicBody )
						{
							B3_ASSERT( joint->setIndex == b3_staticSet );
						}
						else if ( setIndex == b3_awakeSet )
						{
							B3_ASSERT( joint->setIndex == b3_awakeSet );
						}
						else if ( setIndex >= b3_firstSleepingSet )
						{
							B3_ASSERT( joint->setIndex == setIndex );
						}

						b3JointSim* jointSim = b3GetJointSim( world, joint );
						B3_ASSERT( jointSim->jointId == jointId );
						B3_ASSERT( jointSim->bodyIdA == joint->edges[0].bodyId );
						B3_ASSERT( jointSim->bodyIdB == joint->edges[1].bodyId );

						jointKey = joint->edges[edgeIndex].nextKey;
					}
				}
			}

			// Validate contacts
			{
				B3_ASSERT( set->contactIndices.count >= 0 );
				totalContactCount += set->contactIndices.count;
				for ( int i = 0; i < set->contactIndices.count; ++i )
				{
					int contactIndex = set->contactIndices.data[i];
					b3Contact* contact = b3Array_Get( world->contacts, contactIndex );
					if ( setIndex == b3_awakeSet )
					{
						// contact should be non-touching if awake
						// or it could be this contact hasn't been transferred yet
						B3_ASSERT( contact->manifoldCount == 0 || ( contact->flags & b3_simStartedTouching ) != 0 );
					}
					B3_ASSERT( contact->setIndex == setIndex );
					B3_ASSERT( contact->colorIndex == B3_NULL_INDEX );
					B3_ASSERT( contact->localIndex == i );
				}
			}

			// Validate joints
			{
				B3_ASSERT( set->jointSims.count >= 0 );
				totalJointCount += set->jointSims.count;
				for ( int i = 0; i < set->jointSims.count; ++i )
				{
					b3JointSim* jointSim = set->jointSims.data + i;
					b3Joint* joint = b3Array_Get( world->joints, jointSim->jointId );
					B3_ASSERT( joint->setIndex == setIndex );
					B3_ASSERT( joint->colorIndex == B3_NULL_INDEX );
					B3_ASSERT( joint->localIndex == i );
				}
			}

			// Validate islands
			{
				B3_ASSERT( set->islandSims.count >= 0 );
				totalIslandCount += set->islandSims.count;
				for ( int i = 0; i < set->islandSims.count; ++i )
				{
					b3IslandSim* islandSim = set->islandSims.data + i;
					b3Island* island = b3Array_Get( world->islands, islandSim->islandId );
					B3_ASSERT( island->setIndex == setIndex );
					B3_ASSERT( island->localIndex == i );
				}
			}
		}
		else
		{
			B3_ASSERT( set->bodySims.count == 0 );
			B3_ASSERT( set->contactIndices.count == 0 );
			B3_ASSERT( set->jointSims.count == 0 );
			B3_ASSERT( set->islandSims.count == 0 );
			B3_ASSERT( set->bodyStates.count == 0 );
		}
	}

	int setIdCount = b3GetIdCount( &world->solverSetIdPool );
	B3_ASSERT( activeSetCount == setIdCount );

	int bodyIdCount = b3GetIdCount( &world->bodyIdPool );
	B3_ASSERT( totalBodyCount == bodyIdCount );

	int islandIdCount = b3GetIdCount( &world->islandIdPool );
	B3_ASSERT( totalIslandCount == islandIdCount );

	// Validate constraint graph
	for ( int colorIndex = 0; colorIndex < B3_GRAPH_COLOR_COUNT; ++colorIndex )
	{
		b3GraphColor* color = world->constraintGraph.colors + colorIndex;
		int bitCount = 0;

		B3_ASSERT( color->convexContacts.count >= 0 );
		totalContactCount += color->convexContacts.count;
		for ( int i = 0; i < color->convexContacts.count; ++i )
		{
			int contactId = color->convexContacts.data[i];
			b3Contact* contact = b3Array_Get( world->contacts, contactId );
			// contact should be touching in the constraint graph or awaiting transfer to non-touching
			B3_ASSERT( contact->manifoldCount > 0 || ( contact->flags & ( b3_simStoppedTouching | b3_simDisjoint ) ) != 0 );
			B3_ASSERT( contact->setIndex == b3_awakeSet );
			B3_ASSERT( contact->colorIndex == colorIndex );
			B3_ASSERT( contact->localIndex == i );

			int bodyIdA = contact->edges[0].bodyId;
			int bodyIdB = contact->edges[1].bodyId;

			if ( colorIndex < B3_OVERFLOW_INDEX )
			{
				b3Body* bodyA = b3Array_Get( world->bodies, bodyIdA );
				b3Body* bodyB = b3Array_Get( world->bodies, bodyIdB );
				B3_ASSERT( b3GetBit( &color->bodySet, bodyIdA ) == ( bodyA->type == b3_dynamicBody ) );
				B3_ASSERT( b3GetBit( &color->bodySet, bodyIdB ) == ( bodyB->type == b3_dynamicBody ) );

				bitCount += bodyA->type == b3_dynamicBody ? 1 : 0;
				bitCount += bodyB->type == b3_dynamicBody ? 1 : 0;
			}
		}

		totalContactCount += color->contacts.count;
		for ( int i = 0; i < color->contacts.count; ++i )
		{
			int contactId = color->contacts.data[i].contactId;
			b3Contact* contact = b3Array_Get( world->contacts, contactId );
			// contact should be touching in the constraint graph or awaiting transfer to non-touching
			B3_ASSERT( contact->manifoldCount > 0 || ( contact->flags & ( b3_simStoppedTouching | b3_simDisjoint ) ) != 0 );
			B3_ASSERT( contact->setIndex == b3_awakeSet );
			B3_ASSERT( contact->colorIndex == colorIndex );
			B3_ASSERT( contact->localIndex == i );

			int bodyIdA = contact->edges[0].bodyId;
			int bodyIdB = contact->edges[1].bodyId;

			if ( colorIndex < B3_OVERFLOW_INDEX )
			{
				b3Body* bodyA = b3Array_Get( world->bodies, bodyIdA );
				b3Body* bodyB = b3Array_Get( world->bodies, bodyIdB );
				B3_ASSERT( b3GetBit( &color->bodySet, bodyIdA ) == ( bodyA->type == b3_dynamicBody ) );
				B3_ASSERT( b3GetBit( &color->bodySet, bodyIdB ) == ( bodyB->type == b3_dynamicBody ) );

				bitCount += bodyA->type == b3_dynamicBody ? 1 : 0;
				bitCount += bodyB->type == b3_dynamicBody ? 1 : 0;
			}
		}

		B3_ASSERT( color->jointSims.count >= 0 );
		totalJointCount += color->jointSims.count;
		for ( int i = 0; i < color->jointSims.count; ++i )
		{
			b3JointSim* jointSim = color->jointSims.data + i;
			b3Joint* joint = b3Array_Get( world->joints, jointSim->jointId );
			B3_ASSERT( joint->setIndex == b3_awakeSet );
			B3_ASSERT( joint->colorIndex == colorIndex );
			B3_ASSERT( joint->localIndex == i );

			int bodyIdA = joint->edges[0].bodyId;
			int bodyIdB = joint->edges[1].bodyId;

			if ( colorIndex < B3_OVERFLOW_INDEX )
			{
				b3Body* bodyA = b3Array_Get( world->bodies, bodyIdA );
				b3Body* bodyB = b3Array_Get( world->bodies, bodyIdB );
				B3_ASSERT( b3GetBit( &color->bodySet, bodyIdA ) == ( bodyA->type == b3_dynamicBody ) );
				B3_ASSERT( b3GetBit( &color->bodySet, bodyIdB ) == ( bodyB->type == b3_dynamicBody ) );

				bitCount += bodyA->type == b3_dynamicBody ? 1 : 0;
				bitCount += bodyB->type == b3_dynamicBody ? 1 : 0;
			}
		}

		// Validate the bit population for this graph color
		B3_ASSERT( bitCount == b3CountSetBits( &color->bodySet ) );
	}

	int contactIdCount = b3GetIdCount( &world->contactIdPool );
	B3_ASSERT( totalContactCount == contactIdCount );
	B3_ASSERT( totalContactCount == (int)world->broadPhase.pairSet.count );

	int jointIdCount = b3GetIdCount( &world->jointIdPool );
	B3_ASSERT( totalJointCount == jointIdCount );

// Validate shapes
// This is very slow on compounds
#if 0
	int shapeCapacity = b3Array(world->shapeArray).count;
	for (int shapeIndex = 0; shapeIndex < shapeCapacity; shapeIndex += 1)
	{
		b3Shape* shape = world->shapeArray + shapeIndex;
		if (shape->id != shapeIndex)
		{
			continue;
		}

		B3_ASSERT(0 <= shape->bodyId && shape->bodyId < b3Array(world->bodyArray).count);

		b3Body* body = world->bodyArray + shape->bodyId;
		B3_ASSERT(0 <= body->setIndex && body->setIndex < b3Array(world->solverSetArray).count);

		b3SolverSet* set = world->solverSetArray + body->setIndex;
		B3_ASSERT(0 <= body->localIndex && body->localIndex < set->sims.count);

		b3BodySim* bodySim = set->sims.mData + body->localIndex;
		B3_ASSERT(bodySim->bodyId == shape->bodyId);

		bool found = false;
		int shapeCount = 0;
		int index = body->headShapeId;
		while (index != B3_NULL_INDEX)
		{
			b3CheckId(world->shapeArray, index);
			b3Shape* s = world->shapeArray + index;
			if (index == shapeIndex)
			{
				found = true;
			}

			index = s->nextShapeId;
			shapeCount += 1;
		}

		B3_ASSERT(found);
		B3_ASSERT(shapeCount == body->shapeCount);
	}
#endif
}

// Validate contact touching status.
void b3ValidateContacts( b3World* world )
{
	b3ConstraintGraph* graph = &world->constraintGraph;
	int contactCount = world->contacts.count;
	B3_ASSERT( contactCount == b3GetIdCapacity( &world->contactIdPool ) );
	int allocatedContactCount = 0;

	for ( int contactIndex = 0; contactIndex < contactCount; ++contactIndex )
	{
		b3Contact* contact = b3Array_Get( world->contacts, contactIndex );
		if ( contact->contactId == B3_NULL_INDEX )
		{
			continue;
		}

		B3_ASSERT( contact->contactId == contactIndex );

		allocatedContactCount += 1;

		bool touching = ( contact->flags & b3_contactTouchingFlag ) != 0;

		int setId = contact->setIndex;
		b3SolverSet* set = b3GetSolverSet( world, setId );

		if ( setId == b3_awakeSet )
		{
			if ( touching )
			{
				B3_ASSERT( 0 <= contact->colorIndex && contact->colorIndex < B3_GRAPH_COLOR_COUNT );

				if ( ( contact->flags & b3_simMeshContact ) != 0 || contact->colorIndex == B3_OVERFLOW_INDEX )
				{
					b3GraphColor* color = graph->colors + contact->colorIndex;
					int contactId = b3Array_Get( color->contacts, contact->localIndex )->contactId;
					B3_ASSERT( contactId == contactIndex );
				}
				else
				{
					b3GraphColor* color = graph->colors + contact->colorIndex;
					int contactId = *b3Array_Get( color->convexContacts, contact->localIndex );
					B3_ASSERT( contactId == contactIndex );
				}
			}
			else
			{
				B3_ASSERT( contact->colorIndex == B3_NULL_INDEX );
				B3_ASSERT( contact->manifolds == NULL );
				B3_ASSERT( contact->manifoldCount == 0 );

				int* index = b3Array_Get( set->contactIndices, contact->localIndex );
				B3_ASSERT( *index == contactIndex );
			}
		}
		else if ( setId >= b3_firstSleepingSet )
		{
			// Only touching contacts allowed in a sleeping set
			B3_ASSERT( touching == true );
			B3_ASSERT( contact->manifolds != NULL );
			B3_ASSERT( contact->manifoldCount > 0 );
			int* index = b3Array_Get( set->contactIndices, contact->localIndex );
			B3_ASSERT( *index == contactIndex );
		}
		else
		{
			// Sleeping and non-touching contacts belong in the disabled set
			B3_ASSERT( touching == false && setId == b3_disabledSet );
			B3_ASSERT( contact->manifolds == NULL );
			B3_ASSERT( contact->manifoldCount == 0 );
			int* index = b3Array_Get( set->contactIndices, contact->localIndex );
			B3_ASSERT( *index == contactIndex );
		}

		if ( contact->flags & b3_simMeshContact )
		{
			int cacheCount = contact->meshContact.triangleCache.count;
			if ( cacheCount > 0 )
			{
				B3_ASSERT( contact->meshContact.triangleCache.data != NULL );
				B3_ASSERT( contact->meshContact.triangleCache.capacity >= cacheCount );

				b3Shape* shapeA = b3Array_Get( world->shapes, contact->shapeIdA );
				if ( shapeA->type == b3_meshShape )
				{
					int triangleCount = shapeA->mesh.data->triangleCount;
					for ( int i = 0; i < cacheCount; ++i )
					{
						int triangleIndex = contact->meshContact.triangleCache.data[i].triangleIndex;
						B3_ASSERT( 0 <= triangleIndex && triangleIndex < triangleCount );
					}
				}
				else if ( shapeA->type == b3_heightShape )
				{
					int triangleCount = b3GetHeightFieldTriangleCount( shapeA->heightField );
					for ( int i = 0; i < cacheCount; ++i )
					{
						int triangleIndex = contact->meshContact.triangleCache.data[i].triangleIndex;
						B3_ASSERT( 0 <= triangleIndex && triangleIndex < triangleCount );
					}
				}
				else
				{
					B3_ASSERT( shapeA->type == b3_compoundShape );
					b3ChildShape child = b3GetCompoundChild( shapeA->compound, contact->childIndex );
					B3_ASSERT( child.type == b3_meshShape );

					int triangleCount = child.mesh.data->triangleCount;
					for ( int i = 0; i < cacheCount; ++i )
					{
						int triangleIndex = contact->meshContact.triangleCache.data[i].triangleIndex;
						B3_ASSERT( 0 <= triangleIndex && triangleIndex < triangleCount );
					}
				}
			}
		}
	}

	int contactIdCount = b3GetIdCount( &world->contactIdPool );
	B3_ASSERT( allocatedContactCount == contactIdCount );
}

#else

void b3ValidateConnectivity( b3World* world )
{
	B3_UNUSED( world );
}

void b3ValidateSolverSets( b3World* world )
{
	B3_UNUSED( world );
}

void b3ValidateContacts( b3World* world )
{
	B3_UNUSED( world );
}

#endif
