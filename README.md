# Box3D Fork

Forked to add some features and bug fixes for [Houdini Box3D](https://github.com/MysteryPancake/Houdini-Box3D).

### Changes since upstream main

- Weld joints are solved with SIMD, several joints per lane. A graph color that holds only weld joints is solved from a compact per-step array.
- Bodies joined by a joint with `collideConnected` false are looked up in a hash set when the broad phase makes pairs, instead of walking the body's joint list.
- `b3BodyMoveEvent` carries the body's linear and angular velocity at the end of the step (zero for a body that fell asleep), so the application need not call `b3Body_GetLinearVelocity` and `b3Body_GetAngularVelocity` for every moved body.
- Contact impulse events (`b3World_EnableContactImpulseEvents`, off by default): after each step `b3World_GetContactEvents` also lists every manifold point in the awake set that carried normal impulse, with both bodies, their user data and awake state.
- A triangle mesh on a moving kinematic body collides with dynamic bodies it was not already touching. The mesh contact's triangle cache kept its query bounds in world space and skipped the query while the dynamic shape stayed inside them, so it never saw the mesh move.
- `b3Body_SetType` on a body with a compound or height field shape no longer leaves the world locked. The call is still refused, and the world stays usable.
- The spherical joint's cone limit can be elliptical: `b3SphericalJointDef::coneAngleY` and `b3SphericalJoint_SetConeLimits` give the swing toward frame A's y-axis apart from the x-axis. A cone with one angle zero holds that side, so the joint can act as a hinge.
- `b3World_BeginBulkCreate` / `b3World_EndBulkCreate`: the broad-phase proxies of the bodies created between the two calls are put in their trees in one build at the end, instead of one insertion each. Creating a large world is faster and its tree is better built.
- `b3Shape_ComputeWind` returns the force and torque `b3Shape_ApplyWind` would apply, without applying it, waking the body or recording the call, so it can be called from several threads at once while no thread changes the world. Both functions refuse a negative `maxSpeed`.
- World storage is allocated in pages of 64 as worlds are created and freed with the last world in a page, instead of a static array of `B3_MAX_WORLDS` worlds, and `B3_MAX_WORLDS` defaults to 65534 (the 16-bit id limit). A new world takes the lowest free slot. Only the `*_IsValid` functions accept the id of a destroyed world, and not while another thread destroys a world.
- `b3RefitMesh` makes a mesh from another one and new vertex positions, keeping the tree layout and triangle order. It is faster than `b3CreateMesh` for a deforming mesh, and refuses a triangle that became or stopped being degenerate, or a tree that became too loose (`b3GetMeshTreeCost`). `b3CreateMeshTopology` finds the triangles' adjacency once, so a chain of refits need not find it each time.
- `b3World_Collide` runs the start of the next step early for the bodies marked with `b3Body_EnablePreCollide`: it finds new pairs and updates those bodies' contacts at their current transforms, so an application can read them before stepping. The step then keeps them as they are, and its result is the same. With `b3World_EnablePreCollideSweep` on, those bodies' contacts reach as far as the two bodies close over the time step, so a fast body is found before it arrives (bodies given the same `b3Body_SetSweepGroup` number are not searched against each other); the step still moves it as it would without the sweep. Until the shapes meet, such a contact has `b3ContactData::apart` set and no begin event.
- `b3DestroyShapes` destroys several shapes of one body, visiting the body's contacts once instead of once a shape. The world is the same as after `b3DestroyShape` on each.
- A parallel joint's `maxTorque` is the torque it can give. The cap was on the impulse along the joint's solver axes, which are half length or less, so the joint gave at most half of it, and less the further it tilted.

Notes for agents working in this repository are in [CLAUDE.md](CLAUDE.md).

[![Build Status](https://github.com/erincatto/box3d/actions/workflows/build.yml/badge.svg)](https://github.com/erincatto/box3d/actions)
[![CLA assistant](https://cla-assistant.io/readme/badge/erincatto/box3d)](https://cla-assistant.io/erincatto/box3d)

![Box3D Logo](https://box2d.org/images/logo.svg)

Box3D is a 3D physics engine for games.

[![Introducing Box3D](https://img.youtube.com/vi/jr_Fzl2XwKU/maxresdefault.jpg)](https://www.youtube.com/watch?v=jr_Fzl2XwKU)

## Features

### Collision

- Continuous collision detection
- Contact events
- Convex hulls, capsules, spheres, triangle meshes, and height fields
- Multiple shapes per body
- Collision filtering
- Ray casts, shape casts, and overlap queries
- Sensor system
- Character mover

### Physics

- Robust _Soft Step_ rigid body solver
- Continuous physics for fast translations and rotations
- Island based sleep
- Revolute, prismatic, distance, motor, weld, and wheel joints
- Joint limits, motors, springs, and friction
- Joint and contact forces
- Body movement events and sleep notification

### System

- Data-oriented design
- Written in portable C17
- Extensive multithreading and SIMD
- Optimized for large piles of bodies
- Cross platform determinism
- Recording and replay

### Samples

- Uses sokol to run with D3D11 on Windows, Metal on macOS, and OpenGL 4.5 on Linux.
- Graphical user interface with imgui.
- Many samples to demonstrate features and performance.

## Building all platforms

- Install [CMake](https://cmake.org/)
- Install [git](https://git-scm.com/)
- Ensure these run from the command line

## Building with CMake presets (recommended)

This uses the presets in `CMakePresets.json`.

- Windows: `cmake --preset windows` then `cmake --build --preset windows-release`
- Linux: `cmake --preset linux-release` then `cmake --build --preset linux-release`
- macOS: `cmake --preset macos` then `cmake --build --preset macos-release`
- Windows MinGW: `cmake --preset mingw-release` then `cmake --build --preset mingw-release`

Run the samples app (must be in the Box3D directory).

- Windows: `.\build\bin\Release\samples.exe`
- Linux: `./build/bin/samples`
- macOS: `./build/bin/Release/samples`

## Building for Visual Studio

- Install [Visual Studio](https://visualstudio.microsoft.com/)
- Run `build_vs2026.bat`
- Open and build `build/box3d.slnx`

## Building for Linux

- Run `build.sh` from a bash shell
- Results are in the build sub-folder

## Building for Xcode

- mkdir build
- cd build
- cmake -G Xcode ..
- Open `box3d.xcodeproj`
- Select the samples scheme
- Build and run the samples

## Building for Web

- [Emscripten SDK](https://emscripten.org/docs/getting_started/downloads.html)
- `emcmake cmake -B build -DBOX3D_SAMPLES=OFF`
- `cmake --build build`

Box3D uses SSE2 with WebAssembly. Define `BOX3D_DISABLE_SIMD` to disable SSE2.

## Building and installing

- mkdir build
- cd build
- cmake ..
- cmake --build . --config Release
- cmake --install . (might need sudo)

## Using Box3D in your project

The core library has no dependencies beyond the C runtime (and `libm` on Unix). Linking it
gives you the `box3d::box3d` target.

I recommend to use FetchContent:

```cmake
include(FetchContent)
FetchContent_Declare(box3d
  GIT_REPOSITORY https://github.com/erincatto/box3d.git
  GIT_TAG v0.1.0)
FetchContent_MakeAvailable(box3d)

target_link_libraries(my_app PRIVATE box3d::box3d)
```

For a vendored copy or git submodule, point `add_subdirectory` at it:

```cmake
add_subdirectory(extern/box3d)

target_link_libraries(my_app PRIVATE box3d::box3d)
```

To use a copy installed with `cmake --install`, find the package:

```cmake
find_package(box3d 0.1 REQUIRED)

target_link_libraries(my_app PRIVATE box3d::box3d)
```

See [`docs/hello.md`](docs/hello.md) for a minimal first program.

## Compatibility

The Box3D library and samples build and run on Windows, Linux, and Mac.

Box3D only supports 64-bit desktop platforms. 32-bit builds, such as Win32, are not supported.

You will need a compiler that supports C17 to build the Box3D library.

You will need a compiler that supports C++20 to build the samples.

Box3D uses SSE2, AVX2, and Neon (AArch64) SIMD math to improve performance. This can be disabled by
defining `BOX3D_DISABLE_SIMD`. SSE2 is automatically used as a fallback when the CPU doesn't support
AVX2.

## Documentation

The user manual lives in [`docs/`](docs/) and is built with Doxygen. Enable the `BOX3D_DOCS` CMake option and build the `doc` target.

## Community

- [Discord](https://discord.gg/NKYgCBP)

## Contributing

See the [contribution guidelines](https://github.com/erincatto/box3d/blob/main/CONTRIBUTING.md).

## Giving feedback

Please file an issue or start a chat on discord. You can also use [GitHub Discussions](https://github.com/erincatto/box3d/discussions).

## License

Box3D is developed by Erin Catto and uses the [MIT license](https://en.wikipedia.org/wiki/MIT_License).

## Sponsorship

Support development of Box3D through [Github Sponsors](https://github.com/sponsors/erincatto).

Please consider starring this repository and subscribing to my [YouTube channel](https://www.youtube.com/@erin_catto).

## LLM Usage

LLMs are used in the following areas:

- unit tests
- samples app
- migrating code between Box2D and Box3D
- build configuration
- code reviews
- benchmarking

Elsewhere all code is developed and written by me. I take responsibility for every line of code in Box2D/3D.
