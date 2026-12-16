//! Grena3 algorithm implementation.
//!
//! Implements algorithm #3 from Grena (2012).
//!
//! Designed for 2010-2110 with 0.01° accuracy. ~10x faster than SPA.
//!
//! Reference: Grena, R. (2012). Five new algorithms for the computation of sun position from 2010 to 2110.
//! Solar Energy, 86(5), 1323-1337. DOI: <http://dx.doi.org/10.1016/j.solener.2012.01.024>

#![allow(clippy::unreadable_literal)]
#![allow(clippy::many_single_char_names)]
#![allow(clippy::suboptimal_flops)]

use crate::error::check_coordinates;
use crate::events::EventPosition;
use crate::math::{asin, atan2, cos, rem_euclid, sin, sin_cos, sqrt, tan};
use crate::time::JulianDate;
use crate::{Location, RefractionCorrection, Result, SolarPosition};
use core::f64::consts::PI;

pub const REFRACTION_CUTOFF: f64 = 0.0;

/// Angles in radians, independent of observer location.
#[derive(Debug, Clone, Copy)]
pub struct TimeDependent {
    sidereal_time: f64,
    pub alpha: f64,
    pub sin_delta: f64,
    cos_delta: f64,
}

#[inline]
pub fn solar_position(
    latitude: f64,
    longitude: f64,
    refraction: Option<RefractionCorrection>,
    parts: &TimeDependent,
) -> Result<SolarPosition> {
    check_coordinates(latitude, longitude)?;

    position(parts, latitude, longitude).solar_position(parts, refraction)
}

#[inline]
fn refraction_phase(elevation: f64) -> f64 {
    elevation + 0.003138 / (elevation + 0.08919)
}

// Radians on the active branch; callers apply REFRACTION_CUTOFF.
#[inline]
pub fn refraction_correction(elevation: f64, correction: RefractionCorrection) -> f64 {
    (0.08422 * (correction.pressure() / 1000.0))
        / ((273.0 + correction.temperature()) * tan(refraction_phase(elevation)))
}

pub fn refraction_slope_bound(correction: RefractionCorrection) -> f64 {
    // The phase derivative is at most one, and sin(phase) is smallest at the cutoff.
    let (sine, cosine) = sin_cos(refraction_phase(REFRACTION_CUTOFF));
    refraction_correction(REFRACTION_CUTOFF, correction) / (sine * cosine)
}

// Unrefracted angles in radians, with shared terms for the azimuth calculation.
struct Position {
    elevation: f64,
    hour_angle: f64,
    sin_phi: f64,
    cos_phi: f64,
    cos_h: f64,
}

impl Position {
    fn solar_position(
        &self,
        parts: &TimeDependent,
        refraction: Option<RefractionCorrection>,
    ) -> Result<SolarPosition> {
        let e_p = self.elevation;

        // Apply refraction correction if provided and sun is visible
        let delta_re = refraction.map_or(0.0, |correction| {
            if e_p > REFRACTION_CUTOFF {
                refraction_correction(e_p, correction)
            } else {
                0.0
            }
        });

        let z = PI / 2.0 - e_p - delta_re;

        let azimuth = (self.azimuth(parts) + PI).to_degrees();
        let zenith = z.to_degrees();

        SolarPosition::new(azimuth, zenith)
    }

    // Azimuth measured westwards from south.
    fn azimuth(&self, parts: &TimeDependent) -> f64 {
        atan2(
            sin(self.hour_angle),
            self.cos_h * self.sin_phi - parts.sin_delta * self.cos_phi / parts.cos_delta,
        )
    }
}

#[inline]
pub fn time_dependent(time: JulianDate) -> TimeDependent {
    // Continuous UT days from Grena's epoch (2060-01-01), avoiding the calendar
    // formula's rounded hours-to-days constant and its tiny midnight jump.
    let t = time.julian_date() - 2_473_459.5;
    let t_e = t + 1.1574e-5 * time.delta_t();
    let omega_at_e = 0.0172019715 * t_e;

    // Calculate apparent sun longitude (lambda)
    let lambda = -1.388803
        + 1.720279216e-2 * t_e
        + 3.3366e-2 * sin(omega_at_e - 0.06172)
        + 3.53e-4 * sin(2.0 * omega_at_e - 0.1163);

    // Calculate obliquity of ecliptic (epsilon)
    let epsilon = 4.089567e-1 - 6.19e-9 * t_e;

    let s_lambda = sin(lambda);
    let c_lambda = cos(lambda);
    let s_epsilon = sin(epsilon);
    let c_epsilon = sqrt(1.0 - s_epsilon * s_epsilon);

    // Calculate right ascension (alpha)
    let alpha = rem_euclid(atan2(s_lambda * c_epsilon, c_lambda), 2.0 * PI);

    // Calculate declination (delta)
    let delta = asin(s_lambda * s_epsilon);

    let sin_delta = sin(delta);
    let cos_delta = sqrt(1.0 - sin_delta * sin_delta);
    TimeDependent {
        sidereal_time: 1.7528311 + 6.300388099 * t,
        alpha,
        sin_delta,
        cos_delta,
    }
}

fn position(parts: &TimeDependent, latitude: f64, longitude: f64) -> Position {
    // Calculate hour angle (H)
    let h = rem_euclid(
        parts.sidereal_time + longitude.to_radians() - parts.alpha + PI,
        2.0 * PI,
    ) - PI;

    // Calculate topocentric coordinates
    let sin_phi = sin(latitude.to_radians());
    let cos_phi = sqrt(1.0 - sin_phi * sin_phi);
    let s_delta = parts.sin_delta;
    let c_delta = parts.cos_delta;
    let cos_h = cos(h);

    // Roundoff can put the sine just outside [-1, 1] at the zenith or nadir.
    let s_epsilon0 = (sin_phi * s_delta + cos_phi * c_delta * cos_h).clamp(-1.0, 1.0);
    let e_p = asin(s_epsilon0) - 4.26e-5 * sqrt(1.0 - s_epsilon0 * s_epsilon0);

    Position {
        elevation: e_p,
        hour_angle: h,
        sin_phi,
        cos_phi,
        cos_h,
    }
}

#[allow(clippy::unnecessary_wraps)] // Matches the fallible position-provider contract.
pub fn event_position(time: JulianDate, location: Location) -> Result<EventPosition> {
    Ok(event_sample(time, location, None).0)
}

pub fn event_sample(
    time: JulianDate,
    location: Location,
    refraction: Option<RefractionCorrection>,
) -> (EventPosition, Option<f64>) {
    let Location {
        latitude,
        longitude,
    } = location;
    let parts = time_dependent(time);
    let position = position(&parts, latitude, longitude);
    // Match the zenith-to-elevation conversion of the public position.
    let zenith = (PI / 2.0 - position.elevation).to_degrees();
    let geometric = EventPosition {
        elevation: 90.0 - zenith,
        hour_angle: position.hour_angle.to_degrees(),
    };
    let apparent = refraction.and_then(|correction| {
        position
            .solar_position(&parts, Some(correction))
            .ok()
            .map(|p| p.elevation_angle())
    });
    (geometric, apparent)
}
