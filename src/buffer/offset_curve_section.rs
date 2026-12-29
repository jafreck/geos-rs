//! Offset curve section model and section-joining utilities
//! (`geos::operation::buffer::OffsetCurveSection`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/OffsetCurveSection.h`,
//! `src/operation/buffer/OffsetCurveSection.cpp`).

use std::cmp::Ordering;

use crate::core::{CoordinateSequence, GeosResult};
use crate::geom::{Geometry, GeometryFactory};

/// Models a contiguous section of a raw offset curve starting at a given location
/// along the raw curve (`geos::operation::buffer::OffsetCurveSection`).
///
/// The location is encoded as a decimal number whose integer part is the raw-curve
/// segment index and whose fractional part is the fractional distance along that
/// segment. The location of the last segment in the section is also stored to
/// optimize joining consecutive sections together.
#[derive(Debug, Clone)]
pub struct OffsetCurveSection {
    section_pts: CoordinateSequence,
    location: f64,
    loc_last: f64,
}

impl OffsetCurveSection {
    /// Creates a new `OffsetCurveSection` from its coordinate sequence, starting raw
    /// curve location, and ending raw curve segment location.
    #[inline]
    pub fn new(section_pts: CoordinateSequence, location: f64, loc_last: f64) -> Self {
        Self {
            section_pts,
            location,
            loc_last,
        }
    }

    /// Extracts a section from closed ring coordinates `src_pts` spanning vertex indices
    /// `start..=end` (wrapping around the closing vertex when `end <= start`),
    /// matching `OffsetCurveSection::create`.
    pub fn create(
        src_pts: &CoordinateSequence,
        start: usize,
        end: usize,
        loc: f64,
        loc_last: f64,
    ) -> Self {
        if src_pts.len() <= 1 {
            return Self::new(
                CoordinateSequence::with_zm(0, src_pts.has_z(), src_pts.has_m()),
                loc,
                loc_last,
            );
        }

        let ring_segs = src_pts.len() - 1;
        let len = if end <= start {
            src_pts.len() - start + end
        } else {
            end - start + 1
        };

        let mut sec_pts =
            CoordinateSequence::with_zm_capacity(len, src_pts.has_z(), src_pts.has_m());
        for i in 0..len {
            let index = (start + i) % ring_segs;
            sec_pts.push(src_pts.get_xyzm(index));
        }
        Self::new(sec_pts, loc, loc_last)
    }

    /// Returns a read-only reference to the section coordinates
    /// (`OffsetCurveSection::getCoordinates`).
    #[inline]
    pub fn coordinates(&self) -> &CoordinateSequence {
        &self.section_pts
    }

    /// Consumes this section and returns its underlying [`CoordinateSequence`]
    /// (`OffsetCurveSection::releaseCoordinates`).
    #[inline]
    pub fn into_coordinates(self) -> CoordinateSequence {
        self.section_pts
    }

    /// Returns the starting location of this section along the raw offset curve
    /// (`OffsetCurveSection::getLocation`).
    #[inline]
    pub const fn location(&self) -> f64 {
        self.location
    }

    /// Returns the location of the last segment of this section along the raw offset curve.
    #[inline]
    pub const fn loc_last(&self) -> f64 {
        self.loc_last
    }

    /// Orders two sections by their starting location along the raw offset curve
    /// (`OffsetCurveSection::OffsetCurveSectionComparator`).
    #[inline]
    pub fn cmp_by_location(&self, other: &Self) -> Ordering {
        self.location.total_cmp(&other.location)
    }

    /// Converts `sections` into a [`LineString`](crate::geom::LineString) or
    /// [`MultiLineString`](crate::geom::MultiLineString) ordered along the raw offset curve
    /// (`OffsetCurveSection::toGeometry`).
    pub fn to_geometry(
        mut sections: Vec<Self>,
        geom_factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        if sections.is_empty() {
            return Ok(Geometry::LineString(
                geom_factory.create_empty_line_string(false, false),
            ));
        }
        if sections.len() == 1 {
            let cs = sections.pop().expect("len == 1").into_coordinates();
            return Ok(Geometry::LineString(geom_factory.create_line_string(cs)?));
        }

        // Sort sections in order along the offset curve.
        sections.sort_by(Self::cmp_by_location);
        let mut lines = Vec::with_capacity(sections.len());
        for section in sections {
            let cs = section.into_coordinates();
            lines.push(geom_factory.create_line_string(cs)?);
        }
        Ok(Geometry::MultiLineString(
            geom_factory.create_multi_line_string(lines),
        ))
    }

    /// Joins `sections` in order along the raw offset curve into a single
    /// [`LineString`](crate::geom::LineString), removing join vertices that lie on the
    /// same raw curve segment to simplify the result (`OffsetCurveSection::toLine`).
    pub fn to_line(
        mut sections: Vec<Self>,
        geom_factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        if sections.is_empty() {
            return Ok(Geometry::LineString(
                geom_factory.create_empty_line_string(false, false),
            ));
        }
        if sections.len() == 1 {
            let cs = sections.pop().expect("len == 1").into_coordinates();
            return Ok(Geometry::LineString(geom_factory.create_line_string(cs)?));
        }

        // Sort sections in order along the offset curve.
        sections.sort_by(Self::cmp_by_location);

        let has_z = sections.iter().any(|s| s.section_pts.has_z());
        let has_m = sections.iter().any(|s| s.section_pts.has_m());
        let total_pts: usize = sections.iter().map(|s| s.section_pts.len()).sum();
        let mut pts = CoordinateSequence::with_zm_capacity(total_pts, has_z, has_m);

        let mut remove_start_pt = false;
        for i in 0..sections.len() {
            let section = &sections[i];
            let remove_end_pt = if i < sections.len() - 1 {
                let next_start_loc = sections[i + 1].location();
                section.is_end_in_same_segment(next_start_loc)
            } else {
                false
            };

            let sec_pts = section.coordinates();
            let sec_len = sec_pts.len();
            for j in 0..sec_len {
                if (remove_start_pt && j == 0) || (remove_end_pt && j == sec_len - 1) {
                    continue;
                }
                pts.push_unique(sec_pts.get_xyzm(j), false);
            }
            remove_start_pt = remove_end_pt;
        }

        Ok(Geometry::LineString(geom_factory.create_line_string(pts)?))
    }

    #[inline]
    fn is_end_in_same_segment(&self, next_loc: f64) -> bool {
        let seg_index = self.loc_last.floor().round() as i64;
        let next_index = next_loc.floor().round() as i64;
        seg_index == next_index
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryTypeId;

    #[test]
    fn create_handles_normal_wrapping_and_full_ring_ranges() {
        let ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
        ]);

        // Normal range [1..=3] -> 3 points
        let s1 = OffsetCurveSection::create(&ring, 1, 3, 1.0, 2.5);
        assert_eq!(s1.coordinates().len(), 3);
        assert_eq!(s1.coordinates().get_xy(0), CoordinateXY::new(10.0, 0.0));
        assert_eq!(s1.coordinates().get_xy(1), CoordinateXY::new(10.0, 10.0));
        assert_eq!(s1.coordinates().get_xy(2), CoordinateXY::new(0.0, 10.0));

        // Wrapping range [3..=1] -> vertices 3, 0, 1
        let s2 = OffsetCurveSection::create(&ring, 3, 1, 3.0, 0.5);
        assert_eq!(s2.coordinates().len(), 3);
        assert_eq!(s2.coordinates().get_xy(0), CoordinateXY::new(0.0, 10.0));
        assert_eq!(s2.coordinates().get_xy(1), CoordinateXY::new(0.0, 0.0));
        assert_eq!(s2.coordinates().get_xy(2), CoordinateXY::new(10.0, 0.0));

        // Full ring [2..=2] -> vertices 2, 3, 0, 1, 2
        let s3 = OffsetCurveSection::create(&ring, 2, 2, 0.0, 3.0);
        assert_eq!(s3.coordinates().len(), 5);
        assert_eq!(s3.coordinates().get_xy(0), CoordinateXY::new(10.0, 10.0));
        assert_eq!(s3.coordinates().get_xy(4), CoordinateXY::new(10.0, 10.0));
    }

    #[test]
    fn to_geometry_sorts_sections_and_handles_empty_and_single() {
        let gf = GeometryFactory::new();

        let empty = OffsetCurveSection::to_geometry(vec![], &gf).unwrap();
        assert!(empty.is_empty());
        assert_eq!(empty.geometry_type_id(), GeometryTypeId::LineString);

        let sec_b = OffsetCurveSection::new(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
            ]),
            5.2,
            5.8,
        );
        let single = OffsetCurveSection::to_geometry(vec![sec_b.clone()], &gf).unwrap();
        assert_eq!(single.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(single.num_points(), 2);

        let sec_a = OffsetCurveSection::new(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]),
            1.1,
            1.9,
        );
        // Pass in reverse location order; to_geometry must sort ascending.
        let multi = OffsetCurveSection::to_geometry(vec![sec_b, sec_a], &gf).unwrap();
        assert_eq!(multi.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(multi.num_geometries(), 2);
        let first = multi.as_multi_line_string().unwrap().geometry_n(0).unwrap();
        assert_eq!(
            first.coordinates_ro().get_xy(0),
            CoordinateXY::new(0.0, 0.0)
        );
    }

    #[test]
    fn to_line_joins_and_prunes_same_segment_join_vertices() {
        let gf = GeometryFactory::new();

        // Two sections ending and starting in the SAME raw segment (floor(2.3) == floor(2.7) == 2):
        // join vertices (5,0) and (7,0) are removed, producing straight (0,0) -> (10,0).
        let s1 = OffsetCurveSection::new(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]),
            2.0,
            2.3,
        );
        let s2 = OffsetCurveSection::new(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(7.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]),
            2.7,
            2.9,
        );
        let joined_same = OffsetCurveSection::to_line(vec![s2, s1], &gf).unwrap();
        assert_eq!(joined_same.geometry_type_id(), GeometryTypeId::LineString);
        let ls = joined_same.as_line_string().unwrap();
        assert_eq!(ls.num_points(), 2);
        assert_eq!(ls.coordinates_ro().get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(ls.coordinates_ro().get_xy(1), CoordinateXY::new(10.0, 0.0));

        // Two sections in DIFFERENT raw segments (floor(1.9) != floor(3.1)):
        // endpoints are kept, while consecutive duplicate coordinates are collapsed.
        let d1 = OffsetCurveSection::new(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]),
            1.0,
            1.9,
        );
        let d2 = OffsetCurveSection::new(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 5.0),
            ]),
            3.1,
            3.9,
        );
        let joined_diff = OffsetCurveSection::to_line(vec![d1, d2], &gf).unwrap();
        let ls_diff = joined_diff.as_line_string().unwrap();
        assert_eq!(ls_diff.num_points(), 3);
        assert_eq!(
            ls_diff.coordinates_ro().get_xy(1),
            CoordinateXY::new(5.0, 0.0)
        );
    }
}
