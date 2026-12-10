# Notes for agents: fork changes

This is a fork of erincatto/box3d. Everything that differs from upstream `main` is listed here, with how it works and
where to look. Keep this file and the README's "Changes since upstream main" list in step with any further fork change.
Add fork changes as new commits and take upstream changes with a merge: don't amend or force push.
Describe how the code works now, not its history.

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

## Elliptical cone limit on the spherical joint (`src/spherical_joint.c`, `src/joint.h`, `include/box3d/*.h`)

**Problem.** The spherical joint's cone was round: one angle for every direction. A ragdoll's elbow or knee needs a wide
swing one way and little or none the other (Bullet's `btConeTwistConstraint` has two swing spans), and a round cone of
the smaller angle locks it.

**API.** `b3SphericalJointDef::coneAngleY` (negative, the default, is round: `coneAngle`), `b3SphericalJoint_SetConeLimits(
jointId, angleX, angleY)` and `b3SphericalJoint_GetConeLimitY`. `coneAngle` is then the largest swing of frame B's z-axis
toward frame A's x-axis and `coneAngleY` toward its y-axis, each 0 to pi/2 like the round angle. `b3SphericalJoint_SetConeLimit`
sets both. The recorded joint definition has no `coneAngleY`: `b3CreateSphericalJoint` records an elliptical cone as a
`SphericalJointSetConeLimits` call after the create (opcode 0x12, `recording_ops.inl`), so recordings of round cones are
unchanged.

**Solver.** The comment block "Elliptical cones" in `spherical_joint.c` has the maths. The swing of B's z-axis is a tilt
vector in frame A's xy-plane (the swing angle along the direction it leans). `b3GetConeShape` picks the shape from the two
angles: equal angles are round and run upstream's code untouched; an ellipse is one row along the ellipse's normal where
the tilt points; an ellipse whose smaller angle is under `B3_BOX_CONE_RATIO` of the larger is a box, a row per axis,
because a narrow ellipse's normal swings across it just outside its tips. A box row holds the side its tilt is on, and
one under `B3_CONE_LOCK_ANGLE` is held at zero both ways, so a cone of (0, a) is a hinge with a +-a limit.
`b3GetConeRows` makes the rows again from the rotation at each warm start and solve, so a row's direction and its
distance from the limit always agree; a row's Jacobian is the exact rate of the tilt along it (`b3GetConeRowJacobian`),
which is the swing axis for a round cone. Only `coneAngleY` and `swingImpulseY` are added to `b3SphericalJoint` (the
joint sims are a union this is the largest member of, so every joint pays for its fields): the solve leaves the rows'
summed impulse in `swingAxis` for the torque (`b3GetSphericalJointTorque`, which runs inside the step and cannot read
the bodies). A change of shape (`b3SetConeAngles`) starts the impulses again. `b3GetSphericalConeViolation` (the joint
error sum in `joint.c`) and the debug drawing follow the shape.

**Tests.** None in this repo. The Houdini repo's `tests/core_joints.cpp` ("spherical cone shapes") swings a pendulum
against a round, an elliptical and a box cone and one changed live, and a hinge kicked across its locked side;
`core_sidefx.cpp` checks Cone Twist's two limits.

## Computing wind without applying it (`src/shape.c`, `include/box3d/box3d.h`, `include/box3d/types.h`)

**Problem.** `b3Shape_ApplyWind` adds its force and torque straight into the body sim and returns nothing, and there is
no getter for a body's accumulated force. An application cannot see the wind force (to count it with its own forces,
show it or check it), and since the call writes to the world, can wake the body and is recorded, it cannot be run from
several threads.

**API.** `b3Shape_ComputeWind( shapeId, wind, drag, lift, maxSpeed )` returns a `b3WindForce` (force at the body's
center of mass, torque about it, world space) and changes nothing: no wake, no recording. It returns zero for the shapes
and bodies `b3Shape_ApplyWind` ignores, and treats a body outside the awake set (asleep) as at rest, since only awake
bodies have a velocity state.

**How.** `b3ComputeShapeWind` holds the wind maths and reads the velocities from the body state, or zero when there
is none. `b3ShapeTakesWind` holds the shape type, dynamic and disabled checks both functions share.
`b3Shape_ApplyWind` checks its input, records the call, handles sleep and wake, then adds what `b3ComputeShapeWind`
returns to the body sim. Both refuse a negative `maxSpeed`, which would otherwise cap every speed at a negative value
whose square is a full-strength force. `B3_DEBUG_WIND` draws from `b3ComputeShapeWind`, so with it on the function
writes to the world and is not thread-safe.

**Tests.** `ShapeComputeWindTest` (`test/test_shape.c`) steps two identical moving bodies, one with `b3Shape_ApplyWind`
and one with the computed force and torque, for a hull, a sphere and a capsule; and checks a sleeping body stays asleep
and a static one gets zero.

## World pages (`src/physics_world.c`, `include/box3d/constants.h`)

**Problem.** Upstream keeps a static array of `B3_MAX_WORLDS` whole worlds (about 5.9 KB each), so a large cap costs its
full size up front, and an application that keeps many worlds alive has to choose a cap at compile time.

**Fix.** `b3_worldPages` is a table of pointers to pages of `B3_WORLD_PAGE_SIZE` (64) worlds. `b3CreateWorld` pops a
free slot from `b3_freeWorlds` (`b3DestroyWorld` pushes the slot it wipes, and refuses an id whose slot is not in use
or has another generation, so no slot is pushed twice) and, if none is free, `calloc`s the next page and pushes its
other slots; pages are never freed or moved, so a `b3World*` stays valid while other worlds are created.
`box3d.natvis` hard-codes the page size. Pages are outside the user allocator and `b3GetByteCount`, as the
static array was. `b3WorldSlot` is the lookup for ids Box3D handed out; `b3TryGetWorldSlot` returns NULL for an index out
of range or on an unallocated page and is what the `*_IsValid` functions use, so a stale or garbage id is invalid rather
than a crash. `B3_MAX_WORLDS` defaults to 65534, the most a 16-bit world index allows.

**Tests.** `TestWorldRecycle` (`test/test_world.c`) creates 160 worlds (three pages) and checks ids on an unallocated page
are invalid.

## Refitting a mesh (`src/mesh.c`, `include/box3d/collision.h`)

**Problem.** A deforming collider needs a new `b3MeshData` every frame. On an 80,000 triangle grid building and sorting
the tree was about 6 of `b3CreateMesh`'s 16 ms, though the triangles had not changed.

**API.** `b3RefitMesh( mesh, vertices, vertexCount, skippedIndices, skippedCount, maxTreeCost, topology )` returns a new
mesh (the old one is not changed: shapes may still point at it). The skipped triangles are the degenerate ones
`b3CreateMesh` reported. `b3GetMeshTreeCost` is the summed area of the node bounds over the triangles' area.
`b3CreateMeshTopology` / `b3DestroyMeshTopology` make and free a `b3MeshTopology`: the triangles' adjacency, which a
refit keeps, so the caller makes one for the first refit and passes it to every refit after it (NULL finds it again).

**How.** The block up to the vertex rings is copied and the vertices replaced. Nodes are stored parent first, so one
backward pass gives leaf bounds from the triangles and parent bounds from the children. The edge data is computed as in
`b3CreateMesh` (`b3IdentifyEdges`, which adds to the triangle flags, so they are cleared first, and
`b3AppendVertexRings`). Both take a `b3MeshTopology`: the edges shared by exactly two triangles (`b3MeshEdgePair`, in
the order of their first edge) and each vertex's triangle fan. `b3CreateMesh` makes one and frees it; the meshes are
byte for byte those of upstream. On an 80,000 triangle grid finding it is about 3.5 of a refit's 9.5 ms.
It keeps a hash of the triangles it was found from, which `b3RefitMesh` checks with `B3_VALIDATE`.
`b3AppendVertexRings` zeroes only the bytes it adds when it grows the block. A node's split axis is kept: it only orders
ray traversal. It returns NULL for a triangle that is degenerate now, a skipped one that no longer is (it is not in the
mesh, so it would be a hole), bounds that are not sane, a cost above the limit and a topology with another vertex or
triangle count. The result depends on the tree layout and the vertices alone, so a chain of refits drifts nowhere. The
surface area is summed in tree order, so it can differ from `b3CreateMesh`'s in the last bits.

**Tests.** `MeshRefit` (`test/test_mesh.c`): the same vertices give the same block, there and back restores it, a kept
topology gives the same meshes as none, node bounds hold their triangles, and the refusals. The Houdini repo's
`tests/core_mesh.cpp` rests a box on a rippling floor.

## Parallel joint torque cap (`src/parallel_joint.c`)

**Problem.** The joint's two rows are `perpAxisX` / `perpAxisY`, the rates of the quaternion error, which are half length
at no tilt and shrink as the tilt grows. Capping `perpImpulse` at `h * maxTorque` therefore gave half of `maxTorque`, and
0.35 of it at 95 degrees.

**Fix.** `b3SolveParallelJoint` caps the length of the angular impulse the two rows give together, and scales
`perpImpulse` to match. `b3GetParallelJointTorque` already reads that impulse. An unlimited joint is not changed.

**Tests.** None in this repo. The Houdini repo's `tests/core_joints.cpp` reads the torque of a saturated joint at a small
and a large tilt.

## Updating marked bodies' contacts before the step (`src/physics_world.c`, `src/body.c`, `include/box3d/box3d.h`)

**Problem.** An application that acts on contacts before the step (the Houdini plugin breaks glue on an impulse estimate
at the contacts of glued bodies, as Bullet does) can only read the manifolds the last step made, at the transforms that
step began with. A body that started touching since has no contact yet.

**API.** `b3Body_EnablePreCollide( bodyId, flag )` marks a body (`b3_preCollide` in `b3Body::flags`, synced to the sims
like the other flags); `b3World_Collide( worldId, timeStep )` runs pair finding for every moved
proxy, then the narrow phase for the awake contacts of the marked bodies, and processes their touching changes, then
stops. The step that follows finds no new pairs from the same moves, and its narrow phase sees the transforms the
contacts were just updated at, so it recycles them (or makes the same manifold again, matching the same impulses).

**How.** It is the step's own state machine with `b3StepContext::collideOnly` set (`b3RunStep` drives both):
`b3StartStep` records `WorldCollide` instead of `Step` and clears no events, `b3AdvanceStep` skips
`b3PrepareStepContext` (so `world->inv_h`, which joint force getters read, keeps the last step's value) and treats the
solve as skipped, so recycled manifolds are updated in the narrow phase, and after `b3EndCollide` joins the tree rebuild
and stops (`b3EndCollideOnly`). `b3BeginCollide` takes its contacts from `b3GatherPreCollideContacts`: each marked
body's contact list, awake contacts only, a contact between two marked bodies once (from its first body), so the cost
follows the marked bodies, not the scene. The marked bodies are listed in `b3World::preCollideBodies`, rebuilt from the
body flags when `preCollideStale` is set (a mark changed, a marked body was destroyed, a snapshot was restored).

Contact begin events made here are kept for the next step (`b3World::keepBeginEvents`: `b3StartStep` clears them only
when it is not set); end events go into the current buffer, which the step fills and then swaps. So an application
reads the last step's events before calling it, and the next step reports them with its own.

**Same result.** With the sweep off and every dynamic body marked, a world that calls it before each step matches one that does not bit
for bit. With some marked, a contact they start is linked into the constraint graph before the step's other new contacts,
so the graph colors, and with them the solve order, can differ in the last bits.

**Sweep.** Box3D finds a pair only once the fat AABBs overlap (`aabbMargin`) and keeps manifold points only out to
`B3_SPECULATIVE_DISTANCE`, so a body that reaches a marked one within the step has no contact before it and sinks in.
`b3World_EnablePreCollideSweep` (off by default; `world->preCollideSweep`, recorded and saved in the snapshot's world
flags) changes that for contacts with a marked body:
* Pairs: `b3World_Collide` first grows the fat AABBs that may meet a marked body to their shapes' bounds over `timeStep`
  (`b3SweepAwakeBounds`: moved by the velocity plus the step's gravity, widened by the turn), so such a pair is made
  before it touches. Those are the awake marked bodies' and any other awake body's whose swept bounds reach a marked
  shape's (`b3FindSweepReaches`: a temporary tree of the smaller side, the moving unmarked shapes or the marked ones,
  queried with the other, so a few loose bodies near a marked body of thousands of shapes cost a few leaves). Every
  other awake shape is held to its own bounds: a fat AABB more than two margins looser than what it is fitted to (an
  earlier sweep's) shrinks back (`b3FitFatBounds`), since the step's finalize only moves one its shape has left, so a
  body that slowed down would keep the large one and its pairs. A fat AABB that changes is marked moved in place and the
  trees refit after, as finalize does (moving each proxy, remove and insert, cost a tree descent per shape every frame a
  large body falls). With no body marked nothing is visited; bounds grown by the last sweep then stay until their shapes
  leave them.
* Points: in the narrow phase (`b3CollideTask`), a contact with a marked body whose bodies close by more than the
  speculative distance over the last `b3World_Collide`'s time step (`world->preCollideTime`, saved in the snapshot)
  and whose shape B is convex is `b3SweepContactShift`: the time of impact of B translated by the relative motion
  (`b3SweepVelocity`: velocity plus what gravity and the applied force add over the time; `b3ShapeTimeOfImpact`, A
  held still, so meshes and height fields work as A, and a compound as the contact's own child alone: a hit on another
  child is that child's contact's), the manifold made with B moved there. B's bounds move
  with it, in a copy of the shape: a mesh or height field gathers its triangles around them. The anchors are kept
  (relative to the centers of mass, they hold where the two meet). Rotation is left out of the sweep.
* Separations: `b3World_Collide` moves each point's separation back by the shift along the normal, to where the
  bodies are now: what the application reads. A step leaves a point within the speculative distance as it is and
  moves the others back by the whole relative motion plus a step of gravity (`gravityReach`: gravity both bodies
  share is not in the relative motion, and a support can take it from one), so the speculative bias keeps the solver
  off them in every substep. The bodies then move as they would without the sweep (a fast body sinks in and is pushed
  out after the step), the bounce is unchanged, and the contact stays touching. Stopping the body at the surface
  instead spread the push over the points unevenly (Gauss-Seidel with all of them speculative), turning part of a
  flat landing into spin and losing a third of the bounce.
* A swept contact is made again at every update, and the one after it is not recycled
  (`b3_relativeTransformValid` is cleared): its anchors are from where the bodies meet, not from the cached poses.
The contact touches (island links, `b3Body_GetContactData`) as soon as it has these points, up to a step before the
bodies meet. While no point is within the speculative distance it is flagged `b3_contactApartFlag`
(`b3ContactData::apart`), and its begin event waits: `b3_simApartChanged` reports it when the shapes meet (or ends it
if only the sweep holds them again), and a contact that goes without meeting has neither event. An application leaves
apart contacts out of what it reports as touching.

**Tests.** `PreCollideTest` (`test/test_world.c`): a stack and a dropped sphere, all marked, against the same scene
stepped alone (transforms, manifolds, impulses and event counts equal every step); the landing is in the sphere's
contacts before the step that resolves it; a marked body destroyed and its slot reused. `PreCollideSweepTest`: a box
falling at 12 m/s, 0.3 above a resting marked one, has points at separation 0.3 after `b3World_Collide`, while without
the sweep it has none; the swept contact is apart, and after the step both sink in alike with no begin or end event, the
begin coming once the boxes overlap; a box passing 0.2 beside it gets no points; a box falling onto a mesh floor has
points before the step too. `PreCollideSweepShrinkTest`: the falling box, stopped short of the marked one, loses its
pair with it again. `PreCollideSweepManyMarkedTest`: more marked shapes than moving unmarked ones, so the pair is looked
up from the marked side. `PreCollideSweepBounceTest`: a marked box dropped on the ground bounces as high as one in a
world without the sweep (gravity 9.80665, so it reaches the ground in the last substep of a step).

