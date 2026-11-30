//! Core data types for solar positioning calculations.

use crate::math::normalize_degrees_0_to_360;
use crate::{Error, Result};

const SUNRISE_SUNSET_ELEVATION: f64 = -50.0 / 60.0;

/// Geographic coordinates in degrees, with longitude positive east.
///
/// Standard event calculations use sea level. Calculators validate latitude in [-90, 90]
/// and longitude in [-180, 180], rejecting non-finite coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Location {
    /// Latitude in degrees, positive north.
    pub latitude: f64,
    /// Longitude in degrees, positive east.
    pub longitude: f64,
}

/// Predefined elevation angles for sunrise/sunset calculations.
///
/// Corresponds to different twilight definitions for consistent sunrise, sunset, and twilight calculations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Horizon {
    /// Standard sunrise/sunset (sun's upper limb touches horizon, accounting for refraction)
    SunriseSunset,
    /// Civil twilight (sun is 6° below horizon)
    CivilTwilight,
    /// Nautical twilight (sun is 12° below horizon)
    NauticalTwilight,
    /// Astronomical twilight (sun is 18° below horizon)
    AstronomicalTwilight,
    /// Custom elevation angle
    Custom(f64),
}

impl Horizon {
    /// Gets the elevation angle in degrees for this horizon definition.
    ///
    /// Negative values indicate the sun is below the horizon.
    #[must_use]
    pub const fn elevation_angle(&self) -> f64 {
        match self {
            Self::SunriseSunset => SUNRISE_SUNSET_ELEVATION, // Accounts for refraction and sun's radius
            Self::CivilTwilight => -6.0,
            Self::NauticalTwilight => -12.0,
            Self::AstronomicalTwilight => -18.0,
            Self::Custom(angle) => *angle,
        }
    }
}

/// Solar-centre elevation and observation settings for a bounded crossing search.
///
/// Matches the elevation returned by [`crate::SolarPositions`] with these settings.
/// Height changes topocentric parallax; it does not lower the visible horizon.
///
/// ```
/// use solar_positioning::{ElevationTarget, Location, RefractionCorrection, SolarPositions};
///
/// let target = ElevationTarget {
///     angle: 10.0,
///     height: 190.0,
///     refraction: Some(RefractionCorrection::standard()),
/// };
/// let rise = SolarPositions::new().next_elevation_rise_from_julian(
///     2_460_389.5, 2_460_390.5,
///     Location { latitude: 48.21, longitude: 16.37 }, 69.184, target,
/// )?;
/// assert!(rise.is_some());
/// # Ok::<(), solar_positioning::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElevationTarget {
    /// Elevation in degrees, geometric with no refraction or apparent with refraction.
    pub angle: f64,
    /// Observer height in metres above sea level; Grena3 requires zero.
    pub height: f64,
    /// Atmospheric correction, or `None` for geometric elevation.
    pub refraction: Option<RefractionCorrection>,
}

/// Atmospheric conditions for refraction correction in solar position calculations.
///
/// Atmospheric refraction bends light rays, causing the apparent sun position to differ
/// from its true geometric position by up to ~0.6° near the horizon.
///
/// # Example
/// ```
/// # use solar_positioning::RefractionCorrection;
/// // Standard atmospheric conditions at sea level
/// let standard = RefractionCorrection::standard();
/// assert_eq!(standard.pressure(), 1013.25);
/// assert_eq!(standard.temperature(), 15.0);
///
/// // Custom conditions for high altitude or different climate
/// let custom = RefractionCorrection::new(900.0, -5.0).unwrap();
/// assert_eq!(custom.pressure(), 900.0);
/// assert_eq!(custom.temperature(), -5.0);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RefractionCorrection {
    /// Atmospheric pressure in millibars (hPa)
    pressure: f64,
    /// Temperature in degrees Celsius
    temperature: f64,
}

impl RefractionCorrection {
    /// Creates a new refraction correction with the specified atmospheric conditions.
    ///
    /// # Errors
    /// Returns `InvalidPressure` unless pressure is finite, positive and at most 2000 hPa.
    /// Returns `InvalidTemperature` unless temperature is finite, greater than -273°C and at most 100°C.
    ///
    /// # Example
    /// ```
    /// # use solar_positioning::RefractionCorrection;
    /// let correction = RefractionCorrection::new(1013.25, 15.0).unwrap();
    /// assert_eq!(correction.pressure(), 1013.25);
    /// assert_eq!(correction.temperature(), 15.0);
    /// ```
    pub fn new(pressure: f64, temperature: f64) -> Result<Self> {
        if !pressure.is_finite() || pressure <= 0.0 || pressure > 2000.0 {
            return Err(Error::InvalidPressure { value: pressure });
        }
        // The refraction formula divides by 273 + temperature.
        if !temperature.is_finite() || temperature <= -273.0 || temperature > 100.0 {
            return Err(Error::InvalidTemperature { value: temperature });
        }
        Ok(Self {
            pressure,
            temperature,
        })
    }

    /// Creates refraction correction using standard atmospheric conditions.
    ///
    /// Uses standard sea-level conditions:
    /// - Pressure: 1013.25 millibars (standard atmosphere)
    /// - Temperature: 15.0°C (59°F)
    ///
    /// # Example
    /// ```
    /// # use solar_positioning::RefractionCorrection;
    /// let standard = RefractionCorrection::standard();
    /// assert_eq!(standard.pressure(), 1013.25);
    /// assert_eq!(standard.temperature(), 15.0);
    /// ```
    #[must_use]
    pub const fn standard() -> Self {
        Self {
            pressure: 1013.25,
            temperature: 15.0,
        }
    }

    /// Gets the atmospheric pressure in millibars.
    #[must_use]
    pub const fn pressure(&self) -> f64 {
        self.pressure
    }

    /// Gets the temperature in degrees Celsius.
    #[must_use]
    pub const fn temperature(&self) -> f64 {
        self.temperature
    }
}

/// Solar position in topocentric coordinates.
///
/// Represents the sun's position as seen from a specific point on Earth's surface.
/// Uses the standard astronomical coordinate system where:
/// - Azimuth: 0° = North, measured clockwise to 360°
/// - Zenith angle: 0° = directly overhead (zenith), 90° = horizon, 180° = nadir
/// - Elevation angle: 90° = directly overhead, 0° = horizon, -90° = nadir
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolarPosition {
    /// Azimuth angle in degrees (0° to 360°, 0° = North, increasing clockwise)
    azimuth: f64,
    /// Zenith angle in degrees (0° to 180°, 0° = zenith, 90° = horizon)
    zenith_angle: f64,
}

impl SolarPosition {
    /// Creates a new solar position from azimuth and zenith angle.
    ///
    /// # Errors
    /// Returns error if azimuth or zenith angles are outside valid ranges.
    ///
    /// # Example
    /// ```
    /// # use solar_positioning::SolarPosition;
    /// let position = SolarPosition::new(180.0, 30.0).unwrap();
    /// assert_eq!(position.azimuth(), 180.0);
    /// assert_eq!(position.zenith_angle(), 30.0);
    /// assert_eq!(position.elevation_angle(), 60.0);
    /// ```
    pub fn new(azimuth: f64, zenith_angle: f64) -> Result<Self> {
        if !azimuth.is_finite() {
            return Err(Error::ComputationError {
                message: "azimuth is not finite",
            });
        }
        if !zenith_angle.is_finite() {
            return Err(Error::ComputationError {
                message: "zenith angle is not finite",
            });
        }
        if !(0.0..=180.0).contains(&zenith_angle) {
            return Err(Error::ComputationError {
                message: "zenith angle must be between 0° and 180°",
            });
        }

        Ok(Self {
            azimuth: normalize_degrees_0_to_360(azimuth),
            zenith_angle,
        })
    }

    /// Gets the azimuth angle in degrees (0° to 360°, 0° = North, increasing clockwise).
    #[must_use]
    pub const fn azimuth(&self) -> f64 {
        self.azimuth
    }

    /// Gets the zenith angle in degrees (0° to 180°, 0° = zenith, 90° = horizon).
    #[must_use]
    pub const fn zenith_angle(&self) -> f64 {
        self.zenith_angle
    }

    /// Gets the elevation angle in degrees.
    ///
    /// This is the complement of the zenith angle: elevation = 90° - zenith.
    #[must_use]
    pub fn elevation_angle(&self) -> f64 {
        90.0 - self.zenith_angle
    }

    /// Returns whether the Sun's centre is above 0° elevation.
    ///
    /// This uses the position's elevation, not the [`Horizon::SunriseSunset`] threshold.
    #[must_use]
    pub fn is_sun_up(&self) -> bool {
        self.elevation_angle() > 0.0
    }

    /// Returns whether the Sun's centre is at or below 0° elevation.
    ///
    /// This is the complement of [`Self::is_sun_up`].
    #[must_use]
    pub fn is_sun_down(&self) -> bool {
        self.elevation_angle() <= 0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_horizon_elevation_angles() {
        assert_eq!(Horizon::SunriseSunset.elevation_angle(), -50.0 / 60.0);
        assert_eq!(Horizon::CivilTwilight.elevation_angle(), -6.0);
        assert_eq!(Horizon::NauticalTwilight.elevation_angle(), -12.0);
        assert_eq!(Horizon::AstronomicalTwilight.elevation_angle(), -18.0);

        assert_eq!(Horizon::Custom(-3.0).elevation_angle(), -3.0);
    }

    #[test]
    fn test_azimuth_normalization_extremes() {
        for (azimuth, expected) in [
            (1e20, 280.0),
            (-1e20, 80.0),
            (f64::MAX, 128.0),
            (-f64::MAX, 232.0),
            (-1e-20, 0.0),
            (-f64::from_bits(1), 0.0),
        ] {
            let position = SolarPosition::new(azimuth, 90.0).unwrap();
            assert_eq!(position.azimuth(), expected, "azimuth {azimuth}");
            assert!((0.0..360.0).contains(&position.azimuth()));
        }
    }

    #[test]
    fn solar_position_validates_angles() {
        assert_eq!(SolarPosition::new(-90.0, 90.0).unwrap().azimuth(), 270.0);
        for (azimuth, zenith) in [(f64::NAN, 90.0), (0.0, f64::NAN), (0.0, -1.0), (0.0, 181.0)] {
            assert!(matches!(
                SolarPosition::new(azimuth, zenith),
                Err(Error::ComputationError { .. })
            ));
        }
    }

    #[test]
    fn test_solar_position_sun_state() {
        for (zenith, up) in [(0.0, true), (90.0, false), (180.0, false)] {
            let position = SolarPosition::new(180.0, zenith).unwrap();
            assert_eq!(position.is_sun_up(), up);
            assert_eq!(position.is_sun_down(), !up);
        }
    }

    #[test]
    fn refraction_correction_validates_atmosphere() {
        assert!(RefractionCorrection::new(2000.0, 100.0).is_ok());
        assert!(RefractionCorrection::new(1013.25, -272.999).is_ok());
        for pressure in [0.0, -1.0, 2001.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                RefractionCorrection::new(pressure, 15.0),
                Err(Error::InvalidPressure { .. })
            ));
        }
        for temperature in [-273.15, -273.0, 101.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                RefractionCorrection::new(1013.25, temperature),
                Err(Error::InvalidTemperature { .. })
            ));
        }
    }
}
