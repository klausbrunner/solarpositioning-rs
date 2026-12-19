# Changelog

## Unreleased

## [0.8.1] - 2026-12-19

### Changed

- Speed up solar event searches, especially when collecting a day's events.

## [0.8.0] - 2026-11-26

### Changed

- **BREAKING**: Replace Chrono with Jiff for timestamps and local calendar dates.
- Use 100 ms resolution for solar-event searches.

### Fixed

- Match crossing elevations to positions.
- Count exact crossings at the interval end, including with refraction.
- Resolve grazing events more efficiently and cap unresolved searches.

## [0.7.2] - 2026-10-19

### Fixed

- Correct sign of SPA's fourth-order obliquity coefficient (improves position accuracy for dates far from 2000).

## [0.7.1] - 2026-10-12

### Added

- Add position-consistent elevation crossings with observer height and optional refraction, through `ElevationTarget` and `SolarPositions::next_elevation_rise/set` (chrono and numeric APIs).

### Changed

- **BREAKING**: `for_time_from_julian` now returns `Result`; `estimate_from_date_like` borrows its input.

### Fixed

- Enforce position models' UT/TT date ranges and preserve exact chrono boundaries in event validation.
- Restore access to the Earth radius vector through `PreparedPositions::earth_radius_vector` (SPA only).
- Restore `right_ascension` and `declination` getters on `PreparedPositions`, in degrees for both models.
- Keep normalized azimuths in [0°, 360°), including extreme finite inputs.
- Fix missed shallow crossings at subdivision points.

## [0.7.0] - 2026-09-26

### Changed

- **BREAKING**: Replace position and sunrise/sunset APIs with `SolarPositions`, `PreparedPositions`, `SolarEvents` and `Events<T>`. Public types are exported at the crate root.
- Events use precise SPA, Grena3 or custom positions and support missing or multiple events per day. The standard sunrise horizon is −50/60°.
- **BREAKING**: Replace `time::DeltaT` with `delta_t` functions. Make `Error` non-exhaustive, with `core::error::Error` support also without `std`.
- **BREAKING**: Use the proleptic Gregorian calendar throughout; Grena3 requires zero observer height.
- **BREAKING**: Move to Rust edition 2024 (MSRV 1.85).
- Add `alloc` for event lists; numeric positions and bounded searches work without allocation or chrono.

### Fixed

- Remove Grena3's rounded-hours artifact by using continuous Julian time.
- Prevent SPA roundoff errors at zenith and nadir.
- Reject refraction temperatures at or below −273°C.

## [0.6.1] - 2026-09-25

## [0.6.0] - 2026-09-22

### Changed

- **BREAKING**: Update the default ΔT estimator from 2015 onwards with the [2026 polynomial adaptation](https://klaus.brunners.name/posts/delta-t-polynomials/). This changes estimated values and solar calculations that use them.

## [0.5.3] - 2026-08-12

### Changed

- Improve SPA performance (a little) by reusing trigonometric calculations.

### Fixed

- Reject invalid custom horizons in bulk sunrise/sunset calculations.

## [0.5.2] - 2026-05-03

### Changed

- Preserve UTC day offsets in sunrise/sunset results so events bracket transit consistently.

### Fixed

- Include reference test data in packaged crates.

## [0.5.1] - 2026-03-24

### Added

- Add `SpaTimeDependent` getters for geocentric right ascension, declination, and Earth radius vector.

### Changed

- **BREAKING**: `Horizon` no longer implements `Eq` or `Hash`.
- **BREAKING**: Removed inherent `Error` constructor helpers like `Error::invalid_datetime(...)`; construct enum variants directly instead.

### Fixed

- Restore `libm`-only builds for the documented numeric/no-chrono example path.

## [0.5.0] - 2026-02-22

### Changed

- **BREAKING**: `grena3::calc_t_from_components()` now returns `Result<f64>` instead of `f64` and validates input date/time components.

### Fixed

- SPA sunrise/sunset A.2.2 interpolation recomputes nutation/obliquity per day (pedantic fix for consistency, minimal impact on results).
- Reject invalid/non-finite sunrise/sunset elevation angles with `Error::InvalidElevationAngle` instead of producing invalid outputs.

## [0.4.5] - 2025-12-18

### Fixed

- Fix missing sunrise/twilight events near midnight at timezone boundaries in `chrono` sunrise/sunset APIs.
- Keep sunrise/sunset bracketing transit on the requested local date even when SPA wraps near UTC midnight.

## [0.4.4] - 2025-11-30

### Changed

- Trim `SpaTimeDependent` to only keep values used by `spa_with_time_dependent_parts()`.
- Align single and multi sunrise behaviour in polar conditions. This may result in output changes.

## [0.4.3] - 2025-11-14

### Changed

- fix: make `HoursUtc::day_and_hours` normalise multi-day offsets so the hour component stays within `[0, 24)`.

## [0.4.2] - 2025-10-26

### Fixed

- Prevent local timezone inputs from jumping to the previous civil day when truncating to midnight in SPA calculations.

## [0.4.1] - 2025-10-25

### Added

- More input validation.

### Changed

- Adapt delta T behaviour in sunrise/sunset calculation to match SPA paper more closely.

## [0.4.0] - 2025-10-07

### Added

- Basic sunrise/sunset/twilight calculations without chrono

### Changed

- **BREAKING** Make API more consistent (re-exports changed)

## [0.3.6] - 2025-10-04

### Changed

- reduce dependency footprint and made `chrono` optional
- drop down to Rust 2021 edition (MSRV 1.70)

## [0.3.5] - 2025-10-03

### Changed

- build, documentation, and test fixes

## [0.3.4] - 2025-09-24

### Added

- feat: basic no_std support

## [0.3.3] - 2025-09-23

### Changed

- **BREAKING** fix: remove useless parameters from `spa_with_time_dependent_parts()` and make `SpaTimeDependent` opaque

## [0.3.1] - 2025-09-22

### Changed

- **BREAKING** fix: `DeltaT::estimate_from_date_like()` now takes parameter by value instead of reference

## [0.3.0] - 2025-09-22

### Added

- `RefractionCorrection` struct with validation for atmospheric correction parameters
- Split SPA functions `spa_time_dependent_parts()` and `spa_with_time_dependent_parts()` for performance optimization of coordinate sweeps (same datetime, multiple coordinates)

### Changed

- **BREAKING**: `solar_position()` refraction parameter changed from separate pressure/temperature to `Option<RefractionCorrection>`
- **BREAKING**: Removed `solar_position_no_refraction()` function
- **BREAKING**: `grena3::solar_position()` refraction parameter unified with SPA API

## [0.2.2] - 2025-09-18

### Added

- `DeltaT::estimate_from_date_like()` - convenience method accepting any chrono `Datelike` type

### Fixed

- Polar latitude transit accuracy - sunrise/sunset calculations now apply full iterative corrections for polar conditions, fixing 14-second error at extreme latitudes like Svalbard

## [0.2.1] - 2025-09-16

### Added

- Initial port from Java version
- NREL SPA algorithm
- Grena3 algorithm
- Sunrise/sunset/twilight calculations
- Support for all twilight types
- Delta T estimation
- Atmospheric refraction corrections
- Comprehensive test coverage
- Thread-safe API
