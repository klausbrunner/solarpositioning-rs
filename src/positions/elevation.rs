//! Position-consistent crossings using the geometric event search.

use super::{Model, SolarPositions};
use crate::error::{check_coordinates, check_elevation_angle};
use crate::events::{SearchTime, check_interval, find_elevation_crossing};
use crate::math::sin;
use crate::time::JulianDate;
use crate::{ElevationTarget, Error, Location, Result, grena3, spa};
#[cfg(feature = "jiff")]
use jiff::Timestamp;

impl SolarPositions {
    /// Finds the next rising solar-centre elevation crossing in `(start, end]`.
    ///
    /// Uses continuous UT Julian dates and the same observation settings as positions.
    /// Requires neither Jiff nor allocation. Returns `None` when absent.
    /// Refraction cutoff jumps count as crossings.
    ///
    /// # Errors
    /// Returns an error for invalid coordinates, angle, height, interval or delta T,
    /// times outside the model's UT/TT range, an exhausted search evaluation limit,
    /// a failed computation, or refraction too strong to guarantee a monotonic
    /// elevation mapping.
    pub fn next_elevation_rise_from_julian(
        &self,
        start: f64,
        end: f64,
        location: Location,
        delta_t: f64,
        target: ElevationTarget,
    ) -> Result<Option<f64>> {
        self.elevation_crossing(start, end, location, delta_t, target, 1.0)
    }

    /// Finds the next setting solar-centre elevation crossing in `(start, end]`.
    ///
    /// # Errors
    /// Has the same errors as [`Self::next_elevation_rise_from_julian`].
    pub fn next_elevation_set_from_julian(
        &self,
        start: f64,
        end: f64,
        location: Location,
        delta_t: f64,
        target: ElevationTarget,
    ) -> Result<Option<f64>> {
        self.elevation_crossing(start, end, location, delta_t, target, -1.0)
    }

    /// Finds the next rising solar-centre elevation crossing in `(start, end]`.
    ///
    /// Refraction cutoff jumps count as crossings.
    ///
    /// # Errors
    /// Has the same errors as [`Self::next_elevation_rise_from_julian`].
    #[cfg(feature = "jiff")]
    #[cfg_attr(docsrs, doc(cfg(feature = "jiff")))]
    pub fn next_elevation_rise(
        &self,
        start: Timestamp,
        end: Timestamp,
        location: Location,
        delta_t: f64,
        target: ElevationTarget,
    ) -> Result<Option<Timestamp>> {
        self.elevation_crossing(start, end, location, delta_t, target, 1.0)
    }

    /// Finds the next setting solar-centre elevation crossing in `(start, end]`.
    ///
    /// # Errors
    /// Has the same errors as [`Self::next_elevation_rise_from_julian`].
    #[cfg(feature = "jiff")]
    #[cfg_attr(docsrs, doc(cfg(feature = "jiff")))]
    pub fn next_elevation_set(
        &self,
        start: Timestamp,
        end: Timestamp,
        location: Location,
        delta_t: f64,
        target: ElevationTarget,
    ) -> Result<Option<Timestamp>> {
        self.elevation_crossing(start, end, location, delta_t, target, -1.0)
    }

    fn elevation_crossing<T: SearchTime>(
        self,
        start: T,
        end: T,
        location: Location,
        delta_t: f64,
        target: ElevationTarget,
        direction: f64,
    ) -> Result<Option<T>> {
        check_coordinates(location.latitude, location.longitude)?;
        check_elevation_angle(target.angle)?;
        if !target.height.is_finite()
            || (matches!(self.model, Model::Grena3) && target.height != 0.0)
        {
            return Err(Error::InvalidHeight {
                value: target.height,
            });
        }
        let range = self.model.range();
        check_interval(range, start, end, delta_t)?;
        let Some(angle) = self.geometric_threshold(target)? else {
            return Ok(None);
        };
        let sin_threshold = sin(angle.to_radians());
        let endpoints = [start.julian_day(), end.julian_day()];
        find_elevation_crossing(start, end, location.latitude, direction, |jd| {
            let time = JulianDate::new(jd, delta_t)?;
            let refraction = target.refraction.filter(|_| endpoints.contains(&jd));
            let (geometric, apparent) = match self.model {
                Model::Spa => spa::event_sample(time, location, target.height, refraction),
                Model::Grena3 => grena3::event_sample(time, location, refraction),
            };
            let geometric = geometric.checked()?;
            // Inversion can round an exact apparent match away from the threshold.
            if apparent == Some(target.angle) {
                return Ok(0.0);
            }
            Ok(geometric.sin_elevation() - sin_threshold)
        })
    }

    fn geometric_threshold(self, target: ElevationTarget) -> Result<Option<f64>> {
        let Some(correction) = target.refraction else {
            return Ok(Some(target.angle));
        };
        let (cutoff, slope_bound) = match self.model {
            Model::Spa => (
                spa::REFRACTION_CUTOFF,
                spa::refraction_slope_bound(correction),
            ),
            Model::Grena3 => (
                grena3::REFRACTION_CUTOFF,
                grena3::refraction_slope_bound(correction),
            ),
        };
        if slope_bound >= 1.0 {
            return Err(Error::ComputationError {
                message: "refraction too strong to guarantee monotonic elevation crossings",
            });
        }
        if target.angle <= cutoff {
            return Ok(Some(target.angle));
        }
        let apparent = |angle: f64| {
            angle
                + match self.model {
                    Model::Spa => spa::refraction_correction(angle, correction),
                    Model::Grena3 => {
                        grena3::refraction_correction(angle.to_radians(), correction).to_degrees()
                    }
                }
        };
        if target.angle <= apparent(cutoff) {
            return Ok(Some(cutoff));
        }
        if target.angle > apparent(90.0) {
            return Ok(None);
        }
        let (mut low, mut high) = (cutoff, 90.0);
        // Invert only the continuous active branch, once per search.
        for _ in 0..48 {
            let middle = low + (high - low) / 2.0;
            if apparent(middle) < target.angle {
                low = middle;
            } else {
                high = middle;
            }
        }
        Ok(Some(high))
    }
}
