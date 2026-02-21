# spatial-core
A lightweight Rust crate for spatial positioning using pure math and state ingration with optional filtering.
 - deterministic
 - allocation-light
 - transport-agnostic
 - no dependencies
 - no networking
 - no controller APIs
 - only math + time
**Important**: Rigid body SE(3) transformations, not just quaternions.

```
// Core types 
struct Vec3 { x: f32, y: f32, z: f32 }
struct Quat { w: f32, x: f32, y: f32, z: f32 }
struct Mat4 { m: [[f32; 4]; 4] }

struct Transform {
    position: Vec3,
    rotation: Quat,
    scale: Vec3,
}

// Required Quaternion Operations
- normalize
- conjugate
- inverse
- dot
- slerp
- from_axis_angle
- from_euler (for interop only)
- to_rotation_matrix
- rotate_vec3
- integrate_angular_velocity(ω, dt) // KEY for DualSense gyroscope fusion
``` 

