#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quaternion {
    pub w: f32,
    pub x: f32,
    pub y: f32,
    pub z: f32,
}

impl Quaternion {
    pub const IDENTITY: Self = Self { w: 1.0, x: 0.0, y: 0.0, z: 0.0 };

    #[inline]
    pub fn new(w: f32, x: f32, y: f32, z: f32) -> Self {
        Self { w, x, y, z }
    }

    #[inline]
    pub fn from_axis_angle(axis: [f32; 3], angle: f32) -> Self {
        let half_angle = angle * 0.5;
        let s = half_angle.sin();
        Self {
            w: half_angle.cos(),
            x: axis[0] * s,
            y: axis[1] * s,
            z: axis[2] * s,
        }
    }

    /// Creates a quaternion from Euler angles (roll, pitch, yaw) in radians.
    /// Order: YPR (Yaw-Pitch-Roll)
    pub fn from_euler(roll: f32, pitch: f32, yaw: f32) -> Self {
        let cr = (roll * 0.5).cos();
        let sr = (roll * 0.5).sin();
        let cp = (pitch * 0.5).cos();
        let sp = (pitch * 0.5).sin();
        let cy = (yaw * 0.5).cos();
        let sy = (yaw * 0.5).sin();

        Self {
            w: cr * cp * cy + sr * sp * sy,
            x: sr * cp * cy - cr * sp * sy,
            y: cr * sp * cy + sr * cp * sy,
            z: cr * cp * sy - sr * sp * cy,
        }
    }

    #[inline]
    pub fn norm_squared(&self) -> f32 {
        self.w * self.w + self.x * self.x + self.y * self.y + self.z * self.z
    }

    #[inline]
    pub fn norm(&self) -> f32 {
        self.norm_squared().sqrt()
    }

    #[inline]
    pub fn normalize(&self) -> Self {
        let n = self.norm();
        if n > 0.0 {
            let inv_n = 1.0 / n;
            Self {
                w: self.w * inv_n,
                x: self.x * inv_n,
                y: self.y * inv_n,
                z: self.z * inv_n,
            }
        } else {
            Self::IDENTITY
        }
    }

    #[inline]
    pub fn conjugate(&self) -> Self {
        Self {
            w: self.w,
            x: -self.x,
            y: -self.y,
            z: -self.z,
        }
    }

    #[inline]
    pub fn inverse(&self) -> Self {
        let n2 = self.norm_squared();
        if n2 > 0.0 {
            let inv_n2 = 1.0 / n2;
            Self {
                w: self.w * inv_n2,
                x: -self.x * inv_n2,
                y: -self.y * inv_n2,
                z: -self.z * inv_n2,
            }
        } else {
            Self::IDENTITY
        }
    }

    #[inline]
    pub fn dot(&self, other: &Self) -> f32 {
        self.w * other.w + self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub fn slerp(self, mut other: Self, t: f32) -> Self {
        let mut dot = self.dot(&other);

        if dot < 0.0 {
            other = Self {
                w: -other.w,
                x: -other.x,
                y: -other.y,
                z: -other.z,
            };
            dot = -dot;
        }

        const DOT_THRESHOLD: f32 = 0.9995;
        if dot > DOT_THRESHOLD {
            // Linear interpolation for very close quaternions
            return Self {
                w: self.w + t * (other.w - self.w),
                x: self.x + t * (other.x - self.x),
                y: self.y + t * (other.y - self.y),
                z: self.z + t * (other.z - self.z),
            }.normalize();
        }

        let theta_0 = dot.acos();
        let theta = theta_0 * t;
        let sin_theta = theta.sin();
        let sin_theta_0 = theta_0.sin();

        let s0 = (theta_0 - theta).sin() / sin_theta_0;
        let s1 = sin_theta / sin_theta_0;

        Self {
            w: s0 * self.w + s1 * other.w,
            x: s0 * self.x + s1 * other.x,
            y: s0 * self.y + s1 * other.y,
            z: s0 * self.z + s1 * other.z,
        }
    }

    pub fn rotate_vec3(&self, v: [f32; 3]) -> [f32; 3] {
        let q_v = Quaternion::new(0.0, v[0], v[1], v[2]);
        let res = *self * q_v * self.conjugate();
        [res.x, res.y, res.z]
    }

    /// Converts the quaternion to a 3x3 rotation matrix (row-major).
    pub fn to_rotation_matrix(&self) -> [[f32; 3]; 3] {
        let x2 = self.x + self.x;
        let y2 = self.y + self.y;
        let z2 = self.z + self.z;
        let xx = self.x * x2;
        let xy = self.x * y2;
        let xz = self.x * z2;
        let yy = self.y * y2;
        let yz = self.y * z2;
        let zz = self.z * z2;
        let wx = self.w * x2;
        let wy = self.w * y2;
        let wz = self.w * z2;

        [
            [1.0 - (yy + zz), xy - wz, xz + wy],
            [xy + wz, 1.0 - (xx + zz), yz - wx],
            [xz - wy, yz + wx, 1.0 - (xx + yy)],
        ]
    }

    /// Integrates angular velocity into this quaternion over time dt.
    /// gyro: angular velocity in rad/s (local frame).
    pub fn integrate_angular_velocity(&self, gyro: [f32; 3], dt: f32) -> Self {
        let gyro_mag = (gyro[0] * gyro[0] + gyro[1] * gyro[1] + gyro[2] * gyro[2]).sqrt();
        if gyro_mag < 1e-6 {
            return *self;
        }
        let axis = [gyro[0] / gyro_mag, gyro[1] / gyro_mag, gyro[2] / gyro_mag];
        let delta_q = Quaternion::from_axis_angle(axis, gyro_mag * dt);
        (*self * delta_q).normalize()
    }
}

impl core::ops::Mul for Quaternion {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self {
            w: self.w * rhs.w - self.x * rhs.x - self.y * rhs.y - self.z * rhs.z,
            x: self.w * rhs.x + self.x * rhs.w + self.y * rhs.z - self.z * rhs.y,
            y: self.w * rhs.y - self.x * rhs.z + self.y * rhs.w + self.z * rhs.x,
            z: self.w * rhs.z + self.x * rhs.y - self.y * rhs.x + self.z * rhs.w,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f32::consts::PI;

    #[test]
    fn test_identity() {
        let q = Quaternion::IDENTITY;
        let v = [1.0, 2.0, 3.0];
        assert_eq!(q.rotate_vec3(v), v);
    }

    #[test]
    fn test_rotation() {
        // 90 degrees around Z axis
        let q = Quaternion::from_axis_angle([0.0, 0.0, 1.0], PI / 2.0);
        let v = [1.0, 0.0, 0.0];
        let rotated = q.rotate_vec3(v);
        
        // Should be roughly [0, 1, 0]
        assert!((rotated[0]).abs() < 1e-6);
        assert!((rotated[1] - 1.0).abs() < 1e-6);
        assert!((rotated[2]).abs() < 1e-6);
    }

    #[test]
    fn test_mul() {
        let q1 = Quaternion::from_axis_angle([1.0, 0.0, 0.0], PI / 2.0);
        let q2 = Quaternion::from_axis_angle([1.0, 0.0, 0.0], PI / 2.0);
        let q3 = q1 * q2; // Should be 180 degrees around X
        
        let v = [0.0, 1.0, 0.0];
        let rotated = q3.rotate_vec3(v);
        // Should be [0, -1, 0]
        assert!((rotated[0]).abs() < 1e-6);
        assert!((rotated[1] + 1.0).abs() < 1e-6);
        assert!((rotated[2]).abs() < 1e-6);
    }
}
