use crate::quaternion::Quaternion;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Transform {
    pub position: [f32; 3],
    pub rotation: Quaternion,
    pub scale: [f32; 3],
}

impl Transform {
    pub const IDENTITY: Self = Self {
        position: [0.0, 0.0, 0.0],
        rotation: Quaternion::IDENTITY,
        scale: [1.0, 1.0, 1.0],
    };

    pub fn new(position: [f32; 3], rotation: Quaternion, scale: [f32; 3]) -> Self {
        Self { position, rotation, scale }
    }

    pub fn apply(&self, vector: [f32; 3]) -> [f32; 3] {
        let scaled = [
            vector[0] * self.scale[0],
            vector[1] * self.scale[1],
            vector[2] * self.scale[2],
        ];
        let rotated = self.rotation.rotate_vec3(scaled);
        [
            rotated[0] + self.position[0],
            rotated[1] + self.position[1],
            rotated[2] + self.position[2],
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f32::consts::PI;

    #[test]
    fn test_transform_identity() {
        let t = Transform::IDENTITY;
        let v = [1.0, 2.0, 3.0];
        assert_eq!(t.apply(v), v);
    }

    #[test]
    fn test_transform_full() {
        let t = Transform::new(
            [1.0, 0.0, 0.0],
            Quaternion::from_axis_angle([0.0, 0.0, 1.0], PI / 2.0),
            [2.0, 2.0, 2.0],
        );
        let v = [1.0, 0.0, 0.0];
        let res = t.apply(v);
        
        // Scale: [1, 0, 0] * 2 -> [2, 0, 0]
        // Rotate: [2, 0, 0] 90 deg around Z -> [0, 2, 0]
        // Translate: [0, 2, 0] + [1, 0, 0] -> [1, 2, 0]
        
        assert!((res[0] - 1.0).abs() < 1e-6);
        assert!((res[1] - 2.0).abs() < 1e-6);
        assert!((res[2]).abs() < 1e-6);
    }
}
