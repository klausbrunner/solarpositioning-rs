use solar_positioning::{
    Error, Location, PreparedPositions, RefractionCorrection, SolarEvents, SolarPositions,
    time::JulianDate,
};

const LOCATION: Location = Location {
    latitude: 48.21,
    longitude: 16.37,
};

#[test]
fn prepared_positions_match_single_calls_and_remain_independent() {
    fn assert_traits<T: Copy + Send + Sync>() {}
    assert_traits::<SolarPositions>();
    assert_traits::<PreparedPositions>();

    let time = JulianDate::from_utc(2024, 6, 21, 12, 30, 12.5, 69.184).unwrap();
    let later = JulianDate::from_utc(2024, 6, 21, 18, 30, 12.5, 70.184).unwrap();
    let sao_paulo = Location {
        latitude: -23.55,
        longitude: -46.63,
    };
    for (positions, height) in [
        (SolarPositions::default(), 190.0),
        (SolarPositions::grena3(), 0.0),
    ] {
        let original = positions
            .at_from_julian(time, LOCATION, height, None)
            .unwrap();
        let prepared = positions.for_time_from_julian(time).unwrap();
        let other = positions.for_time_from_julian(later).unwrap();
        assert_ne!(other.at(LOCATION, height, None).unwrap(), original);
        assert_eq!(prepared.at(LOCATION, height, None).unwrap(), original);

        let refraction = Some(RefractionCorrection::standard());
        assert_eq!(
            prepared.at(sao_paulo, height, refraction).unwrap(),
            positions
                .at_from_julian(time, sao_paulo, height, refraction)
                .unwrap()
        );
    }
}

#[test]
fn published_position_examples() {
    let time = JulianDate::from_utc(2003, 10, 17, 19, 30, 30.0, 67.0).unwrap();
    let prepared = SolarPositions::new().for_time_from_julian(time).unwrap();
    // NREL Table A5.1 gives the radius vector (AU) and geocentric angles (degrees).
    assert!((prepared.earth_radius_vector().unwrap() - 0.9965422974).abs() < 1e-10);
    assert!((prepared.right_ascension() - 202.22741).abs() < 0.00001);
    assert!((prepared.declination() - (-9.31434)).abs() < 0.00001);
    let position = SolarPositions::new()
        .at_from_julian(
            time,
            Location {
                latitude: 39.742476,
                longitude: -105.1786,
            },
            1830.14,
            Some(RefractionCorrection::new(820.0, 11.0).unwrap()),
        )
        .unwrap();
    assert!((position.azimuth() - 194.340241).abs() < 0.000001);
    assert!((position.zenith_angle() - 50.111622).abs() < 0.000001);

    // Grena's sample reports angles to five decimal places in radians.
    let time = JulianDate::from_utc(2012, 1, 1, 11, 0, 0.0, 65.0).unwrap();
    let prepared = SolarPositions::grena3().for_time_from_julian(time).unwrap();
    assert_eq!(prepared.earth_radius_vector(), None);
    let position = SolarPositions::grena3()
        .at_from_julian(
            time,
            Location {
                latitude: 0.73117_f64.to_degrees(),
                longitude: 0.21787_f64.to_degrees(),
            },
            0.0,
            Some(RefractionCorrection::new(1000.0, 20.0).unwrap()),
        )
        .unwrap();
    assert!(
        (position.azimuth() - (-0.0591845 + core::f64::consts::PI).to_degrees()).abs() < 0.0004
    );
    assert!((position.zenith_angle() - 1.13381_f64.to_degrees()).abs() < 0.0004);
}

#[test]
fn spa_handles_zenith_and_nadir_roundoff() {
    // These zenith/nadir cases round the cosine just outside [-1, 1].
    for (jd, latitude, longitude, elevation) in [
        (
            2_460_316.0,
            -22.521_369_002_488_342,
            1.401_502_537_686_724_3,
            90.0,
        ),
        (
            2_460_320.0,
            21.989_156_589_016_382,
            -178.172_550_684_033_8,
            -90.0,
        ),
    ] {
        let position = SolarPositions::new()
            .at_from_julian(
                JulianDate::new(jd, 69.184).unwrap(),
                Location {
                    latitude,
                    longitude,
                },
                0.0,
                None,
            )
            .unwrap();
        assert!((position.elevation_angle() - elevation).abs() < 0.000_02);
        assert!(position.azimuth().is_finite());
    }
}

#[test]
fn validates_coordinates_and_heights() {
    let time = JulianDate::from_utc(2024, 6, 21, 12, 0, 0.0, 69.0).unwrap();
    for positions in [SolarPositions::new(), SolarPositions::grena3()] {
        let prepared = positions.for_time_from_julian(time).unwrap();
        for (latitude, longitude, valid) in [
            (90.0, 180.0, true),
            (-90.0, -180.0, true),
            (91.0, 0.0, false),
            (0.0, -181.0, false),
            (f64::NAN, 0.0, false),
            (0.0, f64::INFINITY, false),
        ] {
            let location = Location {
                latitude,
                longitude,
            };
            assert_eq!(prepared.at(location, 0.0, None).is_ok(), valid);
        }
        for height in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
            assert!(matches!(
                prepared.at(LOCATION, height, None),
                Err(Error::InvalidHeight { .. })
            ));
        }
    }
    for height in [-50.0, 190.0] {
        assert!(
            SolarPositions::new()
                .at_from_julian(time, LOCATION, height, None)
                .is_ok()
        );
        assert_eq!(
            SolarPositions::grena3().at_from_julian(time, LOCATION, height, None),
            Err(Error::InvalidHeight { value: height })
        );
    }
}

#[cfg(feature = "jiff")]
#[test]
fn offset_timestamp_matches_utc_components_across_new_year() {
    let time = "2024-01-01T00:00:00.123456789+14:00".parse().unwrap();
    let jd = JulianDate::from_utc(2023, 12, 31, 10, 0, 0.123_456_789, 69.184).unwrap();
    let refraction = Some(RefractionCorrection::standard());
    for (positions, height) in [
        (SolarPositions::new(), -50.0),
        (SolarPositions::grena3(), 0.0),
    ] {
        let actual = positions
            .at(time, LOCATION, height, 69.184, refraction)
            .unwrap();
        let expected = positions
            .at_from_julian(jd, LOCATION, height, refraction)
            .unwrap();
        // Calendar and epoch-based conversions can round to adjacent Julian days in f64.
        assert!((actual.azimuth() - expected.azimuth()).abs() < 1e-6);
        assert!((actual.zenith_angle() - expected.zenith_angle()).abs() < 1e-6);
        for delta_t in [f64::NAN, f64::INFINITY] {
            assert!(positions.for_time(time, delta_t).is_err());
        }
    }
}

#[test]
fn numeric_positions_and_events_respect_model_date_ranges() {
    for (positions, events, first_year, last_year) in [
        (SolarPositions::new(), SolarEvents::new(), -2000, 6000),
        (SolarPositions::grena3(), SolarEvents::grena3(), 2010, 2110),
    ] {
        let start = JulianDate::from_utc(first_year, 1, 1, 0, 0, 0.0, 0.0)
            .unwrap()
            .julian_date();
        let end = JulianDate::from_utc(last_year + 1, 1, 1, 0, 0, 0.0, 0.0)
            .unwrap()
            .julian_date();
        for (jd, delta_t, valid) in [
            (start, 0.0, true),
            (end, 0.0, true),
            (start - 1.0, 86400.0, false), // UT outside, TT inside.
            (end + 1.0, -86400.0, false),
            (start, -1.0, false), // UT inside, TT outside.
            (end, 1.0, false),
            (start + 0.5, -43200.0, true), // Exactly representable TT boundaries.
            (end - 0.5, 43200.0, true),
        ] {
            let time = JulianDate::new(jd, delta_t).unwrap();
            assert_eq!(positions.for_time_from_julian(time).is_ok(), valid);
            assert_eq!(
                positions.at_from_julian(time, LOCATION, 0.0, None).is_ok(),
                valid
            );
            assert_eq!(
                events
                    .next_transit_from_julian(jd, jd, 0.0, delta_t)
                    .is_ok(),
                valid
            );
        }
    }
}

#[cfg(feature = "jiff")]
#[test]
fn timestamp_positions_and_events_preserve_exact_ut_and_tt_boundaries() {
    use jiff::{SignedDuration, civil::date, tz::TimeZone};
    for (positions, events, first_year, last_year) in [
        (SolarPositions::new(), SolarEvents::new(), -2000, 6000),
        (SolarPositions::grena3(), SolarEvents::grena3(), 2010, 2110),
    ] {
        let start = TimeZone::UTC
            .to_timestamp(date(first_year, 1, 1).at(0, 0, 0, 0))
            .unwrap();
        let end = TimeZone::UTC
            .to_timestamp(date(last_year + 1, 1, 1).at(0, 0, 0, 0))
            .unwrap();
        for (time, delta_t, valid) in [
            (start, 0.0, true),
            (end, 0.0, true),
            (start - SignedDuration::from_nanos(1), 1.0, false),
            (end + SignedDuration::from_nanos(1), -1.0, false),
            (start, -1.0, false),
            (end, 1.0, false),
            (start + SignedDuration::from_secs(1), -1.0, true),
            (end - SignedDuration::from_secs(1), 1.0, true),
            (start + SignedDuration::from_nanos(999_999_999), -1.0, false),
            (end - SignedDuration::from_nanos(999_999_999), 1.0, false),
        ] {
            assert_eq!(
                positions.for_time(time, delta_t).is_ok(),
                valid,
                "{time}, delta_t={delta_t}"
            );
            assert_eq!(
                positions.at(time, LOCATION, 0.0, delta_t, None).is_ok(),
                valid
            );
            assert_eq!(events.next_transit(time, time, 0.0, delta_t).is_ok(), valid);
        }
    }
}
