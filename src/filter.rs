use crate::quaternion::Quaternion;

pub struct ComplementaryFilter {
    pub orientation: Quaternion,
    pub alpha: f32,
}

// NOTE - This is a filter for a DualSense controller or (future) a mobile device with a gyroscope and accelerometer. I personally am unsure if this belongs in spatial-core itself but it is primarily vector math related to positioning, so. Perhaps make a library of filters where this one is a angular/planar velocity filter? Not sure.
impl ComplementaryFilter {
    pub fn new(alpha: f32) -> Self {
        Self {
            orientation: Quaternion::IDENTITY,
            alpha,
        }
    }
	
    pub fn update(&mut self, gyro: [f32; 3], accel: [f32; 3], dt: f32) {
        // 1. Prediction from Gyro
        let mut q_predicted = self.orientation.integrate_angular_velocity(gyro, dt);

        // 2. Correction from Accelerometer
        let accel_mag = (accel[0] * accel[0] + accel[1] * accel[1] + accel[2] * accel[2]).sqrt();
        if accel_mag > 1e-3 {
            let a_norm = [accel[0] / accel_mag, accel[1] / accel_mag, accel[2] / accel_mag];

            // In the controller's local frame, gravity is 'down'.
            // If the controller is upright, accel is [0, 0, 1] (sensing 1g up).
            
            // Current world 'up' [0, 0, 1] as seen by the controller in its local frame:
            let predicted_up_local = q_predicted.conjugate().rotate_vec3([0.0, 0.0, 1.0]);

            // We want to rotate predicted_up_local to match a_norm.
            let q_corr = shortest_rotation(predicted_up_local, a_norm);

            // Apply a fraction of the correction
            let q_corr_weighted = Quaternion::IDENTITY.slerp(q_corr, 1.0 - self.alpha);
            
            // q_new = q_predicted * q_corr_weighted.conjugate()
            // This ensures that q_new.conjugate() * world_up = q_corr_weighted * q_predicted.conjugate() * world_up
            q_predicted = (q_predicted * q_corr_weighted.conjugate()).normalize();
        }

        self.orientation = q_predicted;
    }
}

fn shortest_rotation(v1: [f32; 3], v2: [f32; 3]) -> Quaternion {
    let dot = v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
    if dot > 0.9999 {
        return Quaternion::IDENTITY;
    }
    if dot < -0.9999 {
        // 180 degree rotation. Find an orthogonal axis.
        let axis = if v1[0].abs() < 0.8 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let axis = cross(v1, axis);
        let mag = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
        return Quaternion::from_axis_angle([axis[0] / mag, axis[1] / mag, axis[2] / mag], core::f32::consts::PI);
    }

    let axis = cross(v1, v2);
    let mag = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let angle = dot.acos();
    Quaternion::from_axis_angle([axis[0] / mag, axis[1] / mag, axis[2] / mag], angle)
}

fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gyro_only() {
        let mut filter = ComplementaryFilter::new(1.0); // No accel correction
        let dt = 0.1;
        // Rotate at 1 rad/s around Z for 10 steps (1 rad total)
        for _ in 0..10 {
            filter.update([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], dt);
        }
        
        let v = [1.0, 0.0, 0.0];
        let rotated = filter.orientation.rotate_vec3(v);
        
        // After 1 rad (approx 57 deg), x should be cos(1), y should be sin(1)
        assert!((rotated[0] - 1.0f32.cos()).abs() < 1e-6);
        assert!((rotated[1] - 1.0f32.sin()).abs() < 1e-6);
    }

    #[test]
    fn test_accel_correction() {
        let mut filter = ComplementaryFilter::new(0.0); // Full accel correction
        
        // Scenario: Controller tilted 90 deg around X.
        // Local Y points UP. Sensing 1g UP: accel = [0, 1, 0]
        filter.update([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], 0.1);
        
        // Orientation (local-to-world) should take local UP [0,1,0] to world UP [0,0,1]
        let world_up = filter.orientation.rotate_vec3([0.0, 1.0, 0.0]);
        assert!((world_up[0]).abs() < 1e-6);
        assert!((world_up[1]).abs() < 1e-6);
        assert!((world_up[2] - 1.0).abs() < 1e-6);

        // Local Z should now be world -Y
        let world_z = filter.orientation.rotate_vec3([0.0, 0.0, 1.0]);
        assert!((world_z[0]).abs() < 1e-6);
        assert!((world_z[1] + 1.0).abs() < 1e-6);
        assert!((world_z[2]).abs() < 1e-6);
    }
}
