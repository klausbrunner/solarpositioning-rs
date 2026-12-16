//! Solar events found from precise positions, with SPA as the default model.
//!
//! Bounded searches exclude their start and include their end. Pass a returned time
//! as the next start to continue without repeating an event. Rise, set and upper
//! meridian transit are independent. A tangency alone is not a crossing.
//! An exact zero at the end counts if samples within the interval establish a
//! crossing direction.
//!
//! Positions are unrefracted, topocentric solar-centre positions at sea level.
//! [`Horizon::SunriseSunset`] includes the conventional allowance for refraction and
//! solar radius; other horizons use their specified geometric elevation. Brackets
//! are refined to 100 ms, which does not imply equivalent observed-event
//! accuracy. Crossings closer together need not be distinguished.
//! If the evaluation limit is reached, the search returns a computation error.
//!
//! Numeric times are continuous UT Julian dates. Jiff helpers use a proleptic
//! Gregorian calendar, approximating UT1 with UTC. Delta T (TT minus UT1, in seconds)
//! is constant during a search. Both UT and TT must remain in the provider's range.

use crate::error::{check_coordinates, check_elevation_angle};
use crate::math::{cos, sin};
use crate::time::{JulianDate, TimeRange};
use crate::{Error, Horizon, Location, Result, grena3, spa};
use core::ops::RangeInclusive;

#[cfg(feature = "alloc")]
use {
    alloc::{collections::BTreeMap, vec::Vec},
    core::ops::Range,
};
#[cfg(feature = "jiff")]
mod jiff;

const TIME_TOLERANCE: f64 = 0.1 / 3600.0;
const POSITION_ROUNDOFF: f64 = 1e-12;
const HOUR_ANGLE_ROUNDOFF: f64 = 1e-9;
#[cfg(feature = "alloc")]
const HORIZON_STATE_TOLERANCE: f64 = 1e-8;
const MAX_SEARCH_EVALUATIONS: usize = 65_536;

/// Coordinates needed by the event search, in degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EventPosition {
    /// Unrefracted topocentric solar-centre elevation.
    pub elevation: f64,
    /// Geocentric local hour angle, positive west; any full-turn wrapping is accepted.
    pub hour_angle: f64,
}

/// Function-pointer provider used by the built-in calculators.
///
/// Custom calculators can also accept closures through [`SolarEvents::with_provider`].
pub type PositionFn = fn(JulianDate, Location) -> Result<EventPosition>;

/// A reusable solar-event calculator, defaulting to SPA.
///
/// This type owns its provider. Custom providers can be functions or closures; a
/// calculator is `Send` and `Sync` when its provider is.
#[derive(Debug, Clone, Copy)]
pub struct SolarEvents<P = PositionFn> {
    provider: P,
    range: TimeRange,
}

impl SolarEvents {
    /// Creates a calculator using SPA, for years -2000 through 6000.
    #[must_use]
    pub fn new() -> Self {
        Self {
            provider: spa::event_position,
            range: TimeRange::SPA,
        }
    }

    /// Creates a calculator using Grena3, for years 2010 through 2110.
    #[must_use]
    pub fn grena3() -> Self {
        Self {
            provider: grena3::event_position,
            range: TimeRange::GRENA3,
        }
    }
}

impl Default for SolarEvents {
    fn default() -> Self {
        Self::new()
    }
}

impl<P> SolarEvents<P>
where
    P: Fn(JulianDate, Location) -> Result<EventPosition>,
{
    /// Creates a calculator with a custom solar-position model and inclusive year range.
    ///
    /// The provider receives continuous UT/TT Julian dates and a [`Location`]
    /// in degrees (longitude positive east). It must return finite, deterministic
    /// coordinates. This is a solar-model extension, not an arbitrary-object search:
    /// the sines of elevation and hour angle must be continuous, with absolute
    /// second derivatives in hours below `0.1 * abs(cos(latitude)) + 0.0001` and
    /// `0.1`, respectively. Hour angle is independent of latitude and increases
    /// westwards through zero at upper transit.
    ///
    /// # Errors
    /// Returns an error for an empty year range or years outside -2000 through 6000.
    pub fn with_provider(provider: P, years: RangeInclusive<i32>) -> Result<Self> {
        if years.is_empty() || *years.start() < -2000 || *years.end() > 6000 {
            return Err(invalid_time("invalid provider year range"));
        }
        Ok(Self {
            provider,
            range: TimeRange::new(*years.start(), *years.end()),
        })
    }

    /// Finds the next rising crossing in `(start, end]`, using UT Julian dates.
    ///
    /// Returns `None` when absent. This method needs neither Jiff nor allocation.
    ///
    /// # Errors
    /// Returns an error for invalid coordinates, horizon, interval or delta T, times
    /// outside the provider's UT/TT range, a failed/non-finite provider result, or an
    /// interval that cannot be resolved within the search's evaluation limit.
    pub fn next_rise_from_julian(
        &self,
        start: f64,
        end: f64,
        location: Location,
        delta_t: f64,
        horizon: Horizon,
    ) -> Result<Option<f64>> {
        self.crossing(start, end, location, delta_t, horizon, 1.0)
    }

    /// Finds the next setting crossing in `(start, end]`, using UT Julian dates.
    ///
    /// # Errors
    /// Has the same validation and provider errors as [`Self::next_rise_from_julian`].
    pub fn next_set_from_julian(
        &self,
        start: f64,
        end: f64,
        location: Location,
        delta_t: f64,
        horizon: Horizon,
    ) -> Result<Option<f64>> {
        self.crossing(start, end, location, delta_t, horizon, -1.0)
    }

    /// Finds the next upper meridian transit in `(start, end]`, using UT Julian dates.
    ///
    /// Transit is independent of latitude and horizon, and need not coincide with
    /// maximum elevation.
    ///
    /// # Errors
    /// Returns an error for invalid longitude, interval or delta T, times outside
    /// the provider's UT/TT range, a failed/non-finite provider result, or an
    /// interval that cannot be resolved within the search's evaluation limit.
    pub fn next_transit_from_julian(
        &self,
        start: f64,
        end: f64,
        longitude: f64,
        delta_t: f64,
    ) -> Result<Option<f64>> {
        self.transit(start, end, longitude, delta_t)
    }

    /// Collects all events in `[start, end)`, using UT Julian dates.
    ///
    /// Use consecutive UTC midnights for a UTC calendar day, or supply other date
    /// boundaries. Unlike bounded next-event searches, collection includes its
    /// start and excludes its end (to 100 ms resolution).
    ///
    /// # Errors
    /// Has the same validation and provider errors as [`Self::next_rise_from_julian`].
    #[cfg(feature = "alloc")]
    #[cfg_attr(docsrs, doc(cfg(feature = "alloc")))]
    pub fn for_interval_from_julian(
        &self,
        start: f64,
        end: f64,
        location: Location,
        delta_t: f64,
        horizon: Horizon,
    ) -> Result<Events<f64>> {
        self.interval(start..end, location, delta_t)?
            .events(horizon)
    }

    #[cfg(feature = "alloc")]
    fn interval<T: SearchTime>(
        &self,
        interval: Range<T>,
        location: Location,
        delta_t: f64,
    ) -> Result<Interval<'_, P, T>> {
        let Range { start, end } = interval;
        check_coordinates(location.latitude, location.longitude)?;
        check_interval(self.range, start, end, delta_t)?;
        // Include boundary crossings without looking outside the provider's UT/TT range.
        let lookback = start.shift_hours(-TIME_TOLERANCE);
        let search_start = if check_interval(self.range, lookback, end, delta_t).is_ok() {
            lookback
        } else {
            start
        };
        Ok(Interval {
            start,
            end,
            search_start,
            calculator: self,
            location,
            delta_t,
            samples: BTreeMap::new(),
        })
    }

    fn position(&self, jd: f64, location: Location, delta_t: f64) -> Result<EventPosition> {
        (self.provider)(JulianDate::new(jd, delta_t)?, location)?.checked()
    }

    fn crossing<T: SearchTime>(
        &self,
        start: T,
        end: T,
        location: Location,
        delta_t: f64,
        horizon: Horizon,
        direction: f64,
    ) -> Result<Option<T>> {
        check_coordinates(location.latitude, location.longitude)?;
        check_elevation_angle(horizon.elevation_angle())?;
        check_interval(self.range, start, end, delta_t)?;
        let sin_horizon = sin(horizon.elevation_angle().to_radians());
        find_elevation_crossing(start, end, location.latitude, direction, |jd| {
            Ok(self.position(jd, location, delta_t)?.sin_elevation() - sin_horizon)
        })
    }

    fn transit<T: SearchTime>(
        &self,
        start: T,
        end: T,
        longitude: f64,
        delta_t: f64,
    ) -> Result<Option<T>> {
        check_coordinates(0.0, longitude)?;
        check_interval(self.range, start, end, delta_t)?;
        let location = Location {
            latitude: 0.0,
            longitude,
        };
        find_transit(start, end, |jd| self.position(jd, location, delta_t))
    }
}

// One collection query. The position lookup is bound to the observer and delta T.
#[cfg(feature = "alloc")]
struct Interval<'a, P, T> {
    start: T,
    end: T,
    search_start: T,
    calculator: &'a SolarEvents<P>,
    location: Location,
    delta_t: f64,
    samples: BTreeMap<u64, EventPosition>,
}

#[cfg(feature = "alloc")]
impl<P, T> Interval<'_, P, T>
where
    P: Fn(JulianDate, Location) -> Result<EventPosition>,
    T: SearchTime,
{
    fn position(&mut self, jd: f64) -> Result<EventPosition> {
        const MAX_CACHED_POSITIONS: usize = 64;
        let key = jd.to_bits();
        if let Some(&position) = self.samples.get(&key) {
            return Ok(position);
        }
        let position = self.calculator.position(jd, self.location, self.delta_t)?;
        // Keep the first samples, including the shared interval endpoints.
        if self.samples.len() < MAX_CACHED_POSITIONS {
            self.samples.insert(key, position);
        }
        Ok(position)
    }

    fn events(mut self, horizon: Horizon) -> Result<Events<T>> {
        let (initial_sin_elevation, transits) = self.prepare()?;
        self.horizon_events(horizon, initial_sin_elevation, transits)
    }

    fn prepare(&mut self) -> Result<(f64, Vec<T>)> {
        // Hour angle is independent of latitude, so transit can use the same positions.
        let transits =
            self.collect(|t, interval| find_transit(t, interval.end, |jd| interval.position(jd)))?;
        let initial_sin_elevation = self.position(self.start.julian_day())?.sin_elevation();
        Ok((initial_sin_elevation, transits))
    }

    fn horizon_events(
        &mut self,
        horizon: Horizon,
        initial_sin_elevation: f64,
        transits: Vec<T>,
    ) -> Result<Events<T>> {
        check_elevation_angle(horizon.elevation_angle())?;
        let sin_horizon = sin(horizon.elevation_angle().to_radians());
        let state_at_start = HorizonState::from_difference(initial_sin_elevation - sin_horizon);
        Ok(Events {
            start: self.start,
            end: self.end,
            state_at_start,
            rises: self.crossings(sin_horizon, 1.0)?,
            transits,
            sets: self.crossings(sin_horizon, -1.0)?,
        })
    }

    fn crossings(&mut self, sin_horizon: f64, direction: f64) -> Result<Vec<T>> {
        self.collect(|t, interval| {
            find_elevation_crossing(
                t,
                interval.end,
                interval.location.latitude,
                direction,
                |jd| Ok(interval.position(jd)?.sin_elevation() - sin_horizon),
            )
        })
    }

    fn collect(
        &mut self,
        mut next: impl FnMut(T, &mut Self) -> Result<Option<T>>,
    ) -> Result<Vec<T>> {
        let mut cursor = self.search_start;
        let start_jd = self.start.julian_day();
        let end_jd = self.end.julian_day();
        let mut events = Vec::new();
        while let Some(time) = next(cursor, self)? {
            // A timestamp that rounds to the boundary belongs to the following date.
            let jd = time.julian_day();
            if jd >= end_jd {
                break;
            }
            cursor = time;
            if jd >= start_jd {
                if cursor < self.start {
                    cursor = self.start;
                }
                events.push(cursor);
            }
        }
        Ok(events)
    }
}

impl EventPosition {
    pub(crate) const fn checked(self) -> Result<Self> {
        if !self.elevation.is_finite() || !self.hour_angle.is_finite() {
            return Err(Error::ComputationError {
                message: "non-finite solar position",
            });
        }
        Ok(self)
    }

    pub(crate) fn sin_elevation(self) -> f64 {
        sin(self.elevation.to_radians())
    }
}

fn find_transit<T: SearchTime>(
    start: T,
    end: T,
    mut position: impl FnMut(f64) -> Result<EventPosition>,
) -> Result<Option<T>> {
    search(start, end, 0.1, HOUR_ANGLE_ROUNDOFF, |jd| {
        Ok(sin(position(jd)?.hour_angle.to_radians()))
    })
}

// Search a validated interval using a signed difference in sine of elevation.
#[allow(clippy::suboptimal_flops)]
pub(crate) fn find_elevation_crossing<T: SearchTime>(
    start: T,
    end: T,
    latitude: f64,
    direction: f64,
    mut sine_difference: impl FnMut(f64) -> Result<f64>,
) -> Result<Option<T>> {
    // Daily rotation contributes about (2*pi/24)^2*cos(latitude) = 0.069*cos(latitude).
    // Round up to 0.1, with a floor for slower solar motion and parallax at the poles.
    let cos_latitude = cos(latitude.to_radians()).abs();
    let curvature = 0.1 * cos_latitude + 0.0001;
    // The hour-angle term in sine of elevation is multiplied by cos(latitude).
    let roundoff = POSITION_ROUNDOFF + HOUR_ANGLE_ROUNDOFF * cos_latitude;
    search(start, end, curvature, roundoff, |jd| {
        Ok(direction * sine_difference(jd)?)
    })
}

fn search<T: SearchTime>(
    start: T,
    end: T,
    curvature: f64,
    roundoff: f64,
    position: impl FnMut(f64) -> Result<f64>,
) -> Result<Option<T>> {
    let hours = start.hours_until(end);
    if hours == 0.0 {
        return Ok(None);
    }
    // Evaluate exactly the time that will be returned, including timestamp rounding.
    // Otherwise resuming at a returned crossing can rediscover it.
    let mut search = CrossingSearch {
        julian_day: |t| start.at(end, t, hours).julian_day(),
        position,
        curvature,
        roundoff,
        remaining: MAX_SEARCH_EVALUATIONS,
    };
    let b = search.value(hours)?;
    let a = search.value(0.0)?;
    let crossing = search.find(0.0, hours, a, b)?;
    if crossing.is_none() && b == 0.0 {
        let before = (hours - TIME_TOLERANCE).max(0.0);
        // The endpoint slope can differ from the chord slope by at most M*w/2.
        // Use the actual Julian dates to account for timestamp rounding.
        let width = search.sample_width(before, hours);
        let curvature_margin = curvature * width * width / 2.0;
        let rounding_margin = 2.0 * f64::EPSILON;
        if -search.value(before)? > curvature_margin + rounding_margin {
            return Ok(Some(end));
        }
    }
    Ok(crossing.map(|t| start.at(end, t, hours)))
}

/// Position relative to a horizon at the beginning of an interval.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HorizonState {
    /// Above the selected horizon.
    Above,
    /// Below the selected horizon.
    Below,
    /// Within the numerical rounding allowance of the horizon.
    OnHorizon,
}

#[cfg(feature = "alloc")]
impl HorizonState {
    fn from_difference(sine_difference: f64) -> Self {
        if sine_difference.abs() <= HORIZON_STATE_TOLERANCE {
            Self::OnHorizon
        } else if sine_difference > 0.0 {
            Self::Above
        } else {
            Self::Below
        }
    }
}

/// All solar events in an interval with inclusive start and exclusive end.
///
/// Each list is chronological and can be empty or contain multiple events.
/// A skipped calendar date has equal start and end and empty lists.
#[cfg(feature = "alloc")]
#[cfg_attr(docsrs, doc(cfg(feature = "alloc")))]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Events<T> {
    /// Inclusive interval start.
    pub start: T,
    /// Exclusive interval end.
    pub end: T,
    /// Solar-centre state relative to the horizon at start.
    pub state_at_start: HorizonState,
    /// Rising crossings.
    pub rises: Vec<T>,
    /// Upper meridian transits, independent of horizon.
    pub transits: Vec<T>,
    /// Setting crossings.
    pub sets: Vec<T>,
}

#[cfg(feature = "alloc")]
impl<T: PartialOrd> Events<T> {
    /// No horizon crossings and a start above the horizon; false for an empty interval.
    #[must_use]
    pub fn always_above(&self) -> bool {
        self.end > self.start
            && self.state_at_start == HorizonState::Above
            && self.rises.is_empty()
            && self.sets.is_empty()
    }

    /// No horizon crossings and a start below the horizon; false for an empty interval.
    #[must_use]
    pub fn always_below(&self) -> bool {
        self.end > self.start
            && self.state_at_start == HorizonState::Below
            && self.rises.is_empty()
            && self.sets.is_empty()
    }
}

const fn invalid_time(message: &'static str) -> Error {
    Error::InvalidDateTime { message }
}

pub(crate) fn check_interval<T: SearchTime>(
    range: TimeRange,
    start: T,
    end: T,
    delta_t: f64,
) -> Result<()> {
    if !delta_t.is_finite() || end < start {
        return Err(invalid_time("invalid search interval or delta_t"));
    }
    for time in [start, end] {
        if !time.in_range(range, delta_t) {
            return Err(invalid_time(
                "search interval outside provider's supported years",
            ));
        }
    }
    Ok(())
}

// Keep both numeric and timestamp searches on the same algorithm, while evaluating
// the exact representation returned to their respective callers.
pub(crate) trait SearchTime: Copy + PartialOrd {
    fn julian_day(self) -> f64;
    fn hours_until(self, end: Self) -> f64;
    fn shift_hours(self, hours: f64) -> Self;
    fn in_range(self, range: TimeRange, delta_t: f64) -> bool;

    fn at(self, end: Self, hours: f64, duration_hours: f64) -> Self {
        // Preserve the inclusive endpoint exactly through the floating-point round trip.
        if hours == duration_hours {
            return end;
        }
        let time = self.shift_hours(hours);
        if time > end { end } else { time }
    }
}

impl SearchTime for f64 {
    fn julian_day(self) -> f64 {
        self
    }
    fn hours_until(self, end: Self) -> f64 {
        (end - self) * 24.0
    }
    fn shift_hours(self, hours: f64) -> Self {
        self + hours / 24.0
    }
    fn in_range(self, range: TimeRange, delta_t: f64) -> bool {
        range.contains_julian(self, delta_t)
    }
}

struct CrossingSearch<J, F> {
    julian_day: J,
    position: F,
    curvature: f64,
    roundoff: f64,
    remaining: usize,
}

impl<J: Fn(f64) -> f64, F: FnMut(f64) -> Result<f64>> CrossingSearch<J, F> {
    fn sample_width(&self, start: f64, end: f64) -> f64 {
        ((self.julian_day)(end) - (self.julian_day)(start)) * 24.0
    }

    fn value(&mut self, time: f64) -> Result<f64> {
        if self.remaining == 0 {
            return Err(Error::ComputationError {
                message: "solar event search exceeded its evaluation limit",
            });
        }
        self.remaining -= 1;
        (self.position)((self.julian_day)(time))
    }

    fn find(&mut self, start: f64, end: f64, a: f64, b: f64) -> Result<Option<f64>> {
        // Standard interpolation bounds: slope error M*w/2, chord error M*w*w/8.
        // https://dlmf.nist.gov/3.3.E5. Use the actual Julian-date sample spacing,
        // so the margin accounts for position roundoff alone.
        let width = self.sample_width(start, end);
        let curvature_width_squared = self.curvature * width * width;
        let slope_roundoff = 2.0 * self.roundoff;
        let slope_margin = curvature_width_squared / 2.0 + slope_roundoff;
        let change = b - a;
        if change <= -slope_margin
            || ((a > 0.0) == (b > 0.0)
                && a.abs().min(b.abs()) > curvature_width_squared / 8.0 + self.roundoff)
        {
            return Ok(None);
        }
        if change > slope_margin {
            // A strictly increasing interval can cross zero only if its endpoints bracket it.
            if a < 0.0 && b >= 0.0 {
                return self.refine(start, end, a, b).map(Some);
            }
            return Ok(None);
        }
        let duration = end - start;
        if duration <= TIME_TOLERANCE {
            return Ok((a < 0.0 && b > 0.0).then_some(end));
        }
        let mut middle = start + duration / 2.0;
        let mut m = self.value(middle)?;
        // Keep a shallow crossing inside a bracket instead of splitting at zero.
        // Stay strictly inside the interval so both recursive searches progress.
        if m == 0.0 && (a != 0.0 || b != 0.0) {
            middle += TIME_TOLERANCE.min(duration / 4.0);
            m = self.value(middle)?;
        }
        if let Some(left) = self.find(start, middle, a, m)? {
            return Ok(Some(left));
        }
        self.find(middle, end, m, b)
    }

    #[allow(clippy::while_float)] // The projection bounds the number of refinement steps.
    fn refine(&mut self, mut start: f64, mut end: f64, mut a: f64, mut b: f64) -> Result<f64> {
        // ITP (Oliveira & Takahashi): https://doi.org/10.1145/3423597.
        // Use k1 = 0.2 / initial width, k2 = 2, n0 = 1. The projection allows
        // at most one extra iteration over bisection while favouring interpolation.
        let scale = 0.2 / (end - start);
        // Maximum remaining width after a step; halve the allowance each time.
        let mut max_width = TIME_TOLERANCE;
        while max_width < end - start {
            max_width *= 2.0;
        }
        while end - start > TIME_TOLERANCE {
            let width = end - start;
            let middle = start + width / 2.0;
            // Equal values can occur on a rounded zero; use the midpoint then.
            let interpolated = if a == b {
                middle
            } else {
                start - a * width / (b - a)
            };
            let towards_middle = middle - interpolated;
            let truncated = interpolated
                + (scale * width * width)
                    .min(towards_middle.abs())
                    .copysign(towards_middle);
            let radius = (max_width - width / 2.0).max(0.0);
            let trial = middle + (truncated - middle).clamp(-radius, radius);
            let value = self.value(trial)?;
            if value > 0.0 {
                end = trial;
                b = value;
            } else {
                start = trial;
                a = value;
            }
            max_width /= 2.0;
        }
        // Keep the later endpoint, so the next search cannot rediscover this crossing.
        Ok(end)
    }
}
