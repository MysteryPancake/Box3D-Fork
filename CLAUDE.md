# Notes for agents: fork changes

This is a fork of erincatto/box3d. Everything that differs from upstream `main` is listed here, with how it works and
where to look. Keep this file and the README's "Changes since upstream main" list in step with any further fork change.
Describe how the code works now, not its history.

## Angular spring error: swing and twist (`src/math_internal.h`)

**Problem.** The spring error was `b3DeltaQuatToRotation( relQ, targetRotation )`, about `2 * vec( q )` of the combined
rotation. With tilt and twist together the tilt part is scaled by `cos( twist / 2 )`, so a body tilted under gravity and
twisted 180 degrees about its z-axis gets no tilt torque. It settled around 75 to 78 degrees tilt (and could orbit
with low damping).

**Fix.** `b3AngularSpringError( relQ, target )` returns the error in frame A as two parts:
- Tilt: the shortest rotation from the target's z-axis to the current z-axis, built from `1 + dot( a, b )` and
  `cross( a, b )` (half angle form, no `acos`). Exactly 180 degrees apart there is no unique axis, so an axis perpendicular
  to `a` is used.
- Twist: what remains of `relQ * conj( target )` after removing the swing is a rotation about `a`; its angle is
  taken the short way round.

Each part has magnitude `2 * sin( angle / 2 )`, the same as the old error for a pure tilt or a pure twist, so existing
spring behaviour without combined tilt and twist is unchanged. The spherical joint's spring (`spherical_joint.c`, rotated
to the world with `quatA`), the motor joint's angular spring (`motor_joint.c`) and the weld joint's soft angular constraint
(`weld_joint.c`, and its wide kernel `b3WeldAngularErrorW`) all use it. The rest of each spring (softness, `rotationMass`,
impulse) is untouched.

**Not changed.** `b3DeltaQuatToRotation` stays for the prismatic joint's rotation lock, a hard lock and not a spring.
Separate tilt and twist stiffness is not exposed.

**Tests.** `TestAngularSpringTwist` in `test/test_joint.c`: a capsule tilted 70 degrees must be within 5 degrees of upright
after 12 s on a sprung spherical joint with twist 90 and 180 free, and on a sprung motor and a weld joint (each over a
spherical joint that pins the twist) at 90 and 170 degrees. The Houdini repo's `tests/core_joints.cpp` ("spherical spring") covers the spherical case through the wrapper.

## Thin point sets in `b3CreateHull` (`src/hull.c`)

**Problem.** The builder's tolerance scales with float epsilon and the size of the point set. A slab only a few times
`minRadius` thick (about 1.5e-5 of its size; failures seen up to about 1.5e-4 for a 10 unit slab) makes `MergeCoplanar`
judge the top and bottom faces coplanar. They share their whole boundary, so the first loop in
`b3HullBuilder_ConnectFaces` (`edgePrev->twin->face == twin->face`) never reaches a third face and never ends.

**Detection.** `ConnectFaces` returns `bool`. Before changing anything it counts the shared run of edges; reaching the
smaller face's edge count means the faces share everything, so it sets `b3HullBuilder::degenerate` and returns false.
`MergeConcave` and `MergeCoplanar` treat false as "no merge", `MergeFaces` returns, and `b3HullBuilder_Construct` stops
after the vertex that set the flag and returns false. A legitimate merge is never refused: the shared run is always
shorter than both faces' edge counts.

**Recovery.** `b3CreateHull` wraps `b3CreateHullInternal(..., bool* degenerate)`. If the build failed with `degenerate`
set, it retries once on `b3ThickenPoints`: every point is copied to both sides of the thinnest principal axis (Jacobi
eigen-solve of the covariance) by 2e-4 of the size, far above the failing band. The result is a thin but valid hull; if
the retry fails too, `NULL`. Nothing is thickened when the first build works, so existing hulls are unchanged.

**Not done.** Slabs that fail some other way (for example a needle thin on two axes) are not thickened further. No test
in this repo covers it; the Houdini repo's `tests/physics_shapes.cpp` is the place for one.

## Wide weld joint solver (`src/weld_joint_wide.inl`)

**Problem.** Joints were solved one at a time in scalar code. A scene with tens of thousands of weld joints (Glue,
Hard) spent most of its step in joint warm start, solve and relax.

**Kernel.** `weld_joint_wide.inl` is included by `wide4.c` and `wide8.c` after `contact_solver_wide.inl`, so it reuses
that file's wide types and `b3GatherBodies` / `b3ScatterBodies`, and the W4 / W8 choice follows `world->simdWidth` like
the contact solver (`B3_WIDE( name )` gives `nameW4` / `nameW8`). One joint per lane. `b3WeldLanes` holds one group of
`B3_SIMD_WIDTH` joints as plain per-lane float arrays. `b3SolveWeldLanes` / `b3WarmStartWeldLanes` are
`b3SolveWeldJoint` / `b3WarmStartWeldJoint` with the branches turned into lane masks: the quaternion polarity flip,
`fixedRotation`, the spring terms (only joints with a spring use them when `useBias` is false), the swing / twist
angular error (`b3WeldAngularErrorW`, identity target) and the singular check in the point constraint
(`b3SolvePointConstraintW`). Lanes past the end of a group have body index 0 (a static body), so their results are
discarded. Not built when `B3_SIMD_NONE`; `b3GetWeldJointBatchWidth` and `b3GetWeldGroupByteCount` then return 0 and the
scalar path runs.

**Two ways to feed it.** Both need the joints of a group to share no dynamic body, which holds within one graph color.
The overflow color stays scalar.
- Batches (`b3SolveWeldJoints`, `b3WarmStartWeldJoints`): `b3WarmStartJointsTask` / `b3SolveJointsTask` in `solver.c`
  collect the weld joints of a block, gather their lanes from `b3JointSim` on every call and write the impulses back.
  Used for colors that mix joint types. A leftover of one joint goes scalar.
- Groups (`b3PrepareWeldGroup`, `b3WarmStartWeldGroups`, `b3SolveWeldGroups`, `b3StoreWeldGroups`): used for a color whose
  joints are all welds (checked in the solver setup). Joint `i` of the color is lane `i % width` of group `i / width`.
  Each group is prepared straight into the color's `weldConstraints` array in the prepare stage
  (`b3PrepareJointsTask` calls `b3PrepareWeldGroup_Wide`), the substeps read only that array, and the new stage `b3_stageStoreWeldImpulses` writes the impulses back to the joint
  sims at the end (the next step, `b3GetJointReaction` and the feedback read them there). Memory is one stack
  allocation (`weld constraints`) holding the groups and the store stage's blocks. The color's graph blocks become
  `b3_graphWeldBlock` blocks counted in groups. 
  Force and torque thresholds are checked from the group solve (`b3CheckJointThresholds`, shared with the scalar path).

**Step impulse.** Each weld joint adds its final impulse of every substep (after the relax) to `stepLinearImpulse` /
`stepAngularImpulse` (`b3AccumulateJointImpulse` in `joint.c` for the scalar, batch and overflow paths, lane arrays in
`b3WeldLanes` / the group constraint for the wide path, written back by the store stage); the prepare stage zeroes them.
`b3Joint_GetConstraintImpulse` returns them for a weld joint.

**Why groups.** The wide maths alone gave about 3x on solve, but warm start was bound by memory traffic through the large
`b3JointSim` structs. Groups cut the per-joint data from the union-sized sim to one contiguous array.

**Wide prepare.** `b3GatherWeldPrepareLane` (`joint.c`, plain C) reads one joint and its two bodies into a
`b3WeldPrepareLane`. `b3PrepareWeldGroup` (the `.inl`) writes those into the group's lane arrays and does the maths wide:
the frame quaternions and anchors, the angular mass (inverse of the summed inverse inertia, zero and fixed rotation when
singular) and the softness (`b3MakeSoftW`, a joint without its own spring uses the constraint softness). The joint sims
are only read: their prepared fields (`frameA`, `angularMass`, `indexA`, ...) are not updated, and nothing reads them for
a weld in a pure weld color. A prepare block prepares the groups whose first joint it holds, so a group that straddles
two blocks is prepared once, by the earlier block. Lanes past the end of a color use body index 0.

A lane whose bodies cannot rotate (`fixedRotation`) has its angular impulse cleared in the prepare, as the scalar
`b3PrepareWeldJoint` does, so none lingers for warm starting.

**Not done.** Other joint types (spherical, revolute, prismatic, motor, distance, wheel, parallel, pogo, mover) are
scalar. Mixed colors use batches, which still gather, and their prepare is scalar.

**Tests.** None in this repo. The Houdini repo's `tests/core_joints.cpp`, `core_glue.cpp` and `core_sidefx.cpp` run weld
joints; compare their results with the scalar path.

## Joint pair set for pair creation (`src/broad_phase.c`, `src/body.c`, `src/joint.c`)

**Problem.** `b3ShouldBodiesCollide` walked a body's joint list for every candidate shape pair. A pair rejected by a
joint with `collideConnected` false never becomes a contact, so it is not in `pairSet` and is tested again whenever
either shape moves. In a scene where every body has about 14 glue joints this was a large part of the pairs time.

**Fix.** `b3BroadPhase::jointPairSet` holds the key (`b3ShapePairKey( bodyIdA, bodyIdB, 0 )`) of every body pair joined
by at least one joint with `collideConnected` false. `b3ShouldBodiesCollide` returns true at once if either body has no
joints, otherwise it is one `b3ContainsKey`. It is kept in sync in `joint.c`: `b3AddJointPair` when such a joint is
created or has the flag cleared, `b3RemoveJointPairIfUnused` when it is destroyed or the flag is set. The removal walks
the shorter joint list for another joint joining the same two bodies, so two joints between one pair keep the key. The set
is saved and restored with the world snapshot next to `pairSet`. Pair creation only reads it, and it is only written
outside the step.

## Velocities in move events (`include/box3d/types.h`, `src/solver.c`, `src/solver_set.c`)

`b3BodyMoveEvent` has `linearVelocity` and `angularVelocity`, the body's velocities at the end of the step, so an
application that copies every moved body's state needs no per-body getter calls. `b3FinalizeBodiesTask` fills them from
the body state with the transform; the continuous collision pass (`solver.c`) updates the linear velocity of a fast body
it corrects (the angular velocity is not changed there), and `b3TrySleepIsland` (`solver_set.c`) sets both to zero for a
body that fell asleep, as `b3Body_GetLinearVelocity` returns for a sleeping body. Nothing else changes.

## Contact impulse events (`include/box3d/types.h`, `src/solver.c`, `src/contact_solver*.{c,inl}`, `src/physics_world.c`)

`b3World_EnableContactImpulseEvents( worldId, true )` makes `b3World_GetContactEvents` fill `impulseEvents` /
`impulseCount`: one `b3ContactImpulseEvent` per manifold point with `totalNormalImpulse > 0` of every contact in the
awake set, valid until the next step. An event has both shape and body ids, both bodies' user data, the point (A's
center plus `anchorA`, world space), the normal (A to B), the impulse and `awakeA` / `awakeB` (the body was in the awake
set when the event was made, which is before islands fall asleep, so a body that sleeps this step is still awake
here; a static body never is).

It follows the hit event path. The two store-impulse functions (`b3StoreImpulses_Overflow` for overflow contacts, `b3StoreImpulsesW`
for the wide ones) set a bit in a per-worker `impulseEventBitSet` for each contact that carries impulse (only while the
world flag is on), `b3SolverStep` clears the bit sets with the hit ones, ORs the workers' sets together after the hit
events and walks the bits to build the events. Off, the only cost is the flag test in the store loops.

## Mesh contact triangle cache with a moving mesh (`src/mesh_contact.c`)

**Problem.** `b3RefreshCache` keeps the triangles near the dynamic shape in `b3MeshContact::triangleCache`, queried
inside `queryBounds`, and skipped the query while the dynamic shape's world AABB stayed inside `queryBounds`. That holds
only for a static mesh. When a kinematic body carrying a mesh moved toward a dynamic body that stayed put, the AABB never
left the bounds, so the cache stayed as it was made: empty if the shapes were apart when the contact began, so the mesh
passed through the body. It worked only if the contact began with the shapes within the bounds' margin.

**Fix.** `queryBounds` is in the mesh's frame. Each call transforms the dynamic shape's AABB into it
(`b3AABB_Transform` with the inverse mesh transform), compares there, and on a refresh queries the mesh with the bounds
it stored. A moving mesh refreshes the cache once the shape leaves the bounds relative to it. A static mesh behaves as
before apart from the extra transform.

**Tests.** None in this repo. The Houdini repo's `tests/core_mesh.cpp` ("moving kinematic mesh") drives a kinematic mesh
floor into a resting cube from three gaps.

## Graph color count (`include/box3d/constants.h`)

`B3_GRAPH_COLOR_COUNT` is 32 (was 24), so dense joint networks overflow less. The overflow color is still the last one,
the dynamic colors are `B3_GRAPH_COLOR_COUNT - 4`, and the color name tables in `constraint_graph.c`, `joint.c` and
`physics_world.c`, `b3Counters::colorCounts` and the overflow color test scene follow the constant. More colors means
more solver sync points per substep.

## `b3Body_SetType` lock leak (`src/body.c`)

`b3Body_SetType` sets `world->locked` before checking the body's shapes. The refusal for a body with a compound or height
field shape (only static bodies can hold one) returned with the world still locked, so every later call through
`b3GetUnlockedWorld` asserted in debug and did nothing in release. That return now clears `world->locked` first, like the
same-type return above it. The other `world->locked = true` sites in `body.c` were checked for early returns.

**Tests.** None in this repo. Upstream's report has a repro: refuse the type change of a static compound body, then step
a free-falling ball.

## Bulk body creation (`include/box3d/box3d.h`, `src/broad_phase.c`, `src/dynamic_tree.c`)

**Problem.** Creating a shape inserts its proxy in the broad-phase tree (`b3DynamicTree` insertion with sibling search and
rotations). Measured in a world of 100k boxes, that insertion was about 85% of `b3CreateShapeInternal` (1.1 to 1.25 us a
shape, growing slowly with the tree); array growth, the hull database and the shape bounds were about 3% each.

**Fix.** `b3World_BeginBulkCreate` sets `b3BroadPhase::bulk`. While it is set, `b3BroadPhase_CreateProxy` allocates the
proxy (id, category bits, user data) and keeps its leaf node in `b3BroadPhase::pending[type]` instead of inserting it
(`b3DynamicTree_CreateDeferredProxy`). `b3World_EndBulkCreate` clears the flag and calls `b3DynamicTree_InsertPending` for
each tree: it makes room for 2n nodes and runs the rebuild (`b3RebuildWithLeaves`, which `b3DynamicTree_Rebuild` now calls
with no extra leaves) as a full build over the existing leaves plus the pending ones. The moved flags are those the
insertions would have set, so the first step finds the same pairs. Any `b3BroadPhase_MoveProxy` or
`b3BroadPhase_DestroyProxy` first puts the pending leaves in, so a body made and destroyed inside the bulk is safe.

**Not allowed meanwhile.** Queries, ray casts and steps read the trees: do not call them between the two calls.
`world_snapshot.c` saves the trees member by member, so the pending state is not part of a snapshot; do not save one
inside a bulk.

**Result.** 20k boxes: the first step (build and step) 69.6 -> 52.4 ms; 100k boxes: 361 -> 228 ms. Positions after the
step are identical, and later steps are a little faster (9.7 -> 8.5 ms at 20k) because the built tree is better than an
inserted one.

**Tests.** None in this repo. The Houdini repo's `tests/physics_bodies.cpp` (`bulk_create`) compares 1500 boxes made one
by one and in a bulk, with a body destroyed inside it.
