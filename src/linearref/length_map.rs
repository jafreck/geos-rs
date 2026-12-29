//! Mapping between cumulative length and [`LinearLocation`] (`geos::linearref::LengthLocationMap`)
//! matching GEOS 3.15.1 (`include/geos/linearref/LengthLocationMap.h` and
//! `src/linearref/LengthLocationMap.cpp`).

use crate::core::GeosResult;
use crate::geom::Geometry;

use crate::linearref::iterator::LinearIterator;
use crate::linearref::location::LinearLocation;

/// Computes the [`LinearLocation`] for a given cumulative length along a linear [`Geometry`],
/// and conversely computes the cumulative length for a given [`LinearLocation`].
///
/// Negative lengths are measured in reverse from the end of the linear geometry.
/// Out-of-range values are clamped.
#[derive(Debug, Clone, Copy)]
pub struct LengthLocationMap<'a> {
    linear_geom: &'a Geometry,
}

impl LengthLocationMap<'_> {
    /// Computes the [`LinearLocation`] for a given `length` along `linear_geom`, resolving
    /// ambiguous component-boundary locations to the lowest possible index.
    pub fn location(linear_geom: &Geometry, length: f64) -> GeosResult<LinearLocation> {
        LengthLocationMap::new(linear_geom).get_location(length)
    }

    /// Computes the [`LinearLocation`] for a given `length` along `linear_geom`.
    ///
    /// When `resolve_lower` is `true`, ambiguous component-boundary lengths resolve to the lowest
    /// possible index (end of the preceding component); when `false`, they resolve to the start
    /// of the next non-zero-length component if one exists.
    pub fn location_with_resolve(
        linear_geom: &Geometry,
        length: f64,
        resolve_lower: bool,
    ) -> GeosResult<LinearLocation> {
        LengthLocationMap::new(linear_geom).get_location_with_resolve(length, resolve_lower)
    }

    /// Computes the cumulative length along `linear_geom` for the given [`LinearLocation`].
    pub fn length(linear_geom: &Geometry, loc: &LinearLocation) -> GeosResult<f64> {
        LengthLocationMap::new(linear_geom).get_length(loc)
    }
}

impl<'a> LengthLocationMap<'a> {
    /// Creates a new `LengthLocationMap` referencing `linear_geom`.
    #[inline]
    pub const fn new(linear_geom: &'a Geometry) -> Self {
        Self { linear_geom }
    }

    /// Computes the [`LinearLocation`] corresponding to `length`, resolving ambiguous locations
    /// to the lowest possible index.
    ///
    /// Negative lengths are measured backwards from the end of the geometry.
    pub fn get_location(&self, length: f64) -> GeosResult<LinearLocation> {
        let forward_length = if length < 0.0 {
            self.linear_geom.length() + length
        } else {
            length
        };
        self.get_location_forward(forward_length)
    }

    /// Computes the [`LinearLocation`] corresponding to `length`.
    ///
    /// Negative lengths are measured backwards from the end of the geometry.
    /// Ambiguous component-boundary locations are resolved to the lowest index when
    /// `resolve_lower` is `true`, or to the highest applicable component start when `false`.
    pub fn get_location_with_resolve(
        &self,
        length: f64,
        resolve_lower: bool,
    ) -> GeosResult<LinearLocation> {
        let forward_length = if length < 0.0 {
            self.linear_geom.length() + length
        } else {
            length
        };
        let loc = self.get_location_forward(forward_length)?;
        if resolve_lower {
            return Ok(loc);
        }
        self.resolve_higher(&loc)
    }

    fn get_location_forward(&self, length: f64) -> GeosResult<LinearLocation> {
        if length <= 0.0 {
            return Ok(LinearLocation::start());
        }

        let mut total_length = 0.0;
        let mut it = LinearIterator::new(self.linear_geom)?;
        while it.has_next() {
            // Special handling when length references a component endpoint exactly:
            // return the endpoint location of the current component rather than the
            // startpoint of the next component, for consistency with project().
            if it.is_end_of_line() {
                if total_length == length {
                    return Ok(LinearLocation::new(
                        it.component_index(),
                        it.vertex_index(),
                        0.0,
                    ));
                }
            } else if let (Some(p0), Some(p1)) = (it.segment_start(), it.segment_end()) {
                let seg_len = p1.distance(&p0);
                // Length falls strictly inside this segment
                if total_length + seg_len > length {
                    let frac = (length - total_length) / seg_len;
                    return Ok(LinearLocation::new(
                        it.component_index(),
                        it.vertex_index(),
                        frac,
                    ));
                }
                total_length += seg_len;
            }
            it.advance()?;
        }

        // Length is at or beyond end of line
        LinearLocation::get_end_location(self.linear_geom)
    }

    fn resolve_higher(&self, loc: &LinearLocation) -> GeosResult<LinearLocation> {
        let num_geoms = self.linear_geom.num_geometries();
        if num_geoms == 0 {
            return Ok(*loc);
        }
        if !loc.is_endpoint(self.linear_geom)? {
            return Ok(*loc);
        }

        let mut comp_index = loc.component_index();
        // If at or past the last component, cannot resolve any higher
        if comp_index >= num_geoms - 1 {
            return Ok(*loc);
        }

        loop {
            comp_index += 1;
            let is_zero_len = matches!(
                self.linear_geom.geometry_n(comp_index),
                Some(g) if g.length() == 0.0
            );
            if comp_index >= num_geoms - 1 || !is_zero_len {
                break;
            }
        }

        Ok(LinearLocation::new(comp_index, 0, 0.0))
    }

    /// Computes the cumulative length along the referenced linear geometry for `loc`.
    pub fn get_length(&self, loc: &LinearLocation) -> GeosResult<f64> {
        let mut total_length = 0.0;

        let mut it = LinearIterator::new(self.linear_geom)?;
        while it.has_next() {
            if !it.is_end_of_line() {
                if let (Some(p0), Some(p1)) = (it.segment_start(), it.segment_end()) {
                    let seg_len = p1.distance(&p0);
                    if loc.component_index() == it.component_index()
                        && loc.segment_index() == it.vertex_index()
                    {
                        return Ok(total_length + seg_len * loc.segment_fraction());
                    }
                    total_length += seg_len;
                }
            } else if loc.component_index() == it.component_index() {
                return Ok(total_length);
            }
            it.advance()?;
        }

        Ok(total_length)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;

    fn make_line(pts: &[(f64, f64)]) -> Geometry {
        let gf = GeometryFactory::new();
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    fn make_multiline(lines: &[&[(f64, f64)]]) -> Geometry {
        let gf = GeometryFactory::new();
        let geoms = lines
            .iter()
            .map(|pts| {
                let coords: Vec<CoordinateXY> =
                    pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
                gf.create_line_string(CoordinateSequence::from_xy(&coords))
                    .unwrap()
            })
            .collect();
        gf.create_multi_line_string(geoms).into()
    }

    #[test]
    fn location_and_length_roundtrip_on_linestring() {
        let line = make_line(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)]);

        // Start and clamped below start
        assert_eq!(
            LengthLocationMap::location(&line, 0.0).unwrap(),
            LinearLocation::start()
        );
        assert_eq!(
            LengthLocationMap::location(&line, -25.0).unwrap(),
            LinearLocation::start()
        );

        // Interior of first segment
        let loc5 = LengthLocationMap::location(&line, 5.0).unwrap();
        assert_eq!(loc5, LinearLocation::new(0, 0, 0.5));
        assert_eq!(LengthLocationMap::length(&line, &loc5).unwrap(), 5.0);

        // Exact middle vertex
        let loc10 = LengthLocationMap::location(&line, 10.0).unwrap();
        assert_eq!(loc10, LinearLocation::new(0, 1, 0.0));
        assert_eq!(LengthLocationMap::length(&line, &loc10).unwrap(), 10.0);

        // Negative length measured from end (-5 => 15)
        let loc_neg = LengthLocationMap::location(&line, -5.0).unwrap();
        assert_eq!(loc_neg, LinearLocation::new(0, 1, 0.5));
        assert_eq!(LengthLocationMap::length(&line, &loc_neg).unwrap(), 15.0);

        // Exact end vs past end
        let loc_end_exact = LengthLocationMap::location(&line, 20.0).unwrap();
        assert_eq!(loc_end_exact, LinearLocation::new(0, 2, 0.0));
        assert_eq!(
            LengthLocationMap::length(&line, &loc_end_exact).unwrap(),
            20.0
        );

        let loc_past_end = LengthLocationMap::location(&line, 25.0).unwrap();
        assert_eq!(
            loc_past_end,
            LinearLocation::get_end_location(&line).unwrap()
        );
        assert_eq!(
            LengthLocationMap::length(&line, &loc_past_end).unwrap(),
            20.0
        );
    }

    #[test]
    fn resolve_lower_and_higher_across_multiline_and_zero_length_components() {
        let mls = make_multiline(&[
            &[(0.0, 0.0), (10.0, 0.0)],
            &[(15.0, 0.0), (15.0, 0.0)],
            &[(20.0, 0.0), (30.0, 0.0)],
        ]);

        // At exact component 0 endpoint (length 10):
        // resolve_lower = true => (0, 1, 0.0)
        let lower = LengthLocationMap::location_with_resolve(&mls, 10.0, true).unwrap();
        assert_eq!(lower, LinearLocation::new(0, 1, 0.0));
        assert_eq!(LengthLocationMap::length(&mls, &lower).unwrap(), 10.0);

        // resolve_lower = false => skips zero-length component 1 to component 2 start (2, 0, 0.0)
        let higher = LengthLocationMap::location_with_resolve(&mls, 10.0, false).unwrap();
        assert_eq!(higher, LinearLocation::new(2, 0, 0.0));
        assert_eq!(LengthLocationMap::length(&mls, &higher).unwrap(), 10.0);

        // Interior point is unaffected by resolve_lower = false
        let mid = LengthLocationMap::location_with_resolve(&mls, 15.0, false).unwrap();
        assert_eq!(mid, LinearLocation::new(2, 0, 0.5));
        assert_eq!(LengthLocationMap::length(&mls, &mid).unwrap(), 15.0);

        // End of last component cannot resolve higher
        let end = LengthLocationMap::location_with_resolve(&mls, 20.0, false).unwrap();
        assert_eq!(end, LinearLocation::new(2, 1, 0.0));
        assert_eq!(LengthLocationMap::length(&mls, &end).unwrap(), 20.0);
    }

    #[test]
    fn handles_empty_ring_and_errors() {
        let gf = GeometryFactory::new();

        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        assert_eq!(
            LengthLocationMap::location(&empty_ls, 5.0).unwrap(),
            LinearLocation::start()
        );
        assert_eq!(
            LengthLocationMap::length(&empty_ls, &LinearLocation::start()).unwrap(),
            0.0
        );

        let empty_mls: Geometry = gf.create_empty_multi_line_string().into();
        assert_eq!(
            LengthLocationMap::location_with_resolve(&empty_mls, 0.0, false).unwrap(),
            LinearLocation::start()
        );
        assert_eq!(
            LengthLocationMap::length(&empty_mls, &LinearLocation::start()).unwrap(),
            0.0
        );

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        assert!(LengthLocationMap::location(&pt, 1.0).is_err());
        assert!(LengthLocationMap::length(&pt, &LinearLocation::start()).is_err());
    }
}
