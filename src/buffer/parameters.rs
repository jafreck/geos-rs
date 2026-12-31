//! Buffer construction parameters (`geos::operation::buffer::BufferParameters`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/BufferParameters.h`, `src/operation/buffer/BufferParameters.cpp`).

use crate::core::Angle;

/// End cap styles for line buffers (`BufferParameters::EndCapStyle`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum EndCapStyle {
    /// Specifies a round line buffer end cap style (`CAP_ROUND = 1`).
    #[default]
    Round = 1,
    /// Specifies a flat (butt) line buffer end cap style (`CAP_FLAT = 2`).
    Flat = 2,
    /// Specifies a square line buffer end cap style (`CAP_SQUARE = 3`).
    Square = 3,
}

impl EndCapStyle {
    /// Returns the numeric GEOS / C-API code (`1`, `2`, or `3`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }

    /// Converts a numeric GEOS / C-API end cap code into an [`EndCapStyle`].
    #[inline]
    pub const fn from_i32(value: i32) -> Option<Self> {
        match value {
            1 => Some(Self::Round),
            2 => Some(Self::Flat),
            3 => Some(Self::Square),
            _ => None,
        }
    }
}

/// Join styles for outside (reflex) corners between line segments (`BufferParameters::JoinStyle`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum JoinStyle {
    /// Specifies a round join style (`JOIN_ROUND = 1`).
    #[default]
    Round = 1,
    /// Specifies a mitre join style (`JOIN_MITRE = 2`).
    Mitre = 2,
    /// Specifies a bevel join style (`JOIN_BEVEL = 3`).
    Bevel = 3,
}

impl JoinStyle {
    /// Returns the numeric GEOS / C-API code (`1`, `2`, or `3`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }

    /// Converts a numeric GEOS / C-API join style code into a [`JoinStyle`].
    #[inline]
    pub const fn from_i32(value: i32) -> Option<Self> {
        match value {
            1 => Some(Self::Round),
            2 => Some(Self::Mitre),
            3 => Some(Self::Bevel),
            _ => None,
        }
    }
}

/// Contains the parameters which describe how a buffer should be constructed
/// (`geos::operation::buffer::BufferParameters`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BufferParameters {
    quadrant_segments: i32,
    end_cap_style: EndCapStyle,
    join_style: JoinStyle,
    mitre_limit: f64,
    is_single_sided: bool,
}

impl Default for BufferParameters {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl BufferParameters {
    /// The default number of facets into which to divide a fillet of 90 degrees (`8`).
    ///
    /// A value of 8 gives less than 2% max error in the buffer distance.
    /// For a max error of < 1%, use QS = 12.
    /// For a max error of < 0.1%, use QS = 18.
    pub const DEFAULT_QUADRANT_SEGMENTS: i32 = 8;

    /// The default mitre ratio limit (`5.0`).
    pub const DEFAULT_MITRE_LIMIT: f64 = 5.0;

    /// Creates a default set of buffer parameters.
    #[inline]
    pub const fn new() -> Self {
        Self {
            quadrant_segments: Self::DEFAULT_QUADRANT_SEGMENTS,
            end_cap_style: EndCapStyle::Round,
            join_style: JoinStyle::Round,
            mitre_limit: Self::DEFAULT_MITRE_LIMIT,
            is_single_sided: false,
        }
    }

    /// Creates a set of parameters with the given `quadrant_segments` and `end_cap_style`.
    #[cfg(test)]
    #[inline]
    pub(crate) const fn with_quadrant_segments_and_cap(
        quadrant_segments: i32,
        end_cap_style: EndCapStyle,
    ) -> Self {
        Self {
            quadrant_segments,
            end_cap_style,
            ..Self::new()
        }
    }

    /// Creates a set of parameters with the given parameter values.
    #[inline]
    pub(crate) const fn with_params(
        quadrant_segments: i32,
        end_cap_style: EndCapStyle,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> Self {
        Self {
            quadrant_segments,
            end_cap_style,
            join_style,
            mitre_limit,
            is_single_sided: false,
        }
    }

    /// Gets the number of quadrant segments (`BufferParameters::getQuadrantSegments`).
    #[inline]
    pub const fn quadrant_segments(&self) -> i32 {
        self.quadrant_segments
    }

    /// Sets the number of line segments used to approximate an angle fillet in round joins
    /// (`BufferParameters::setQuadrantSegments`).
    #[inline]
    pub fn set_quadrant_segments(&mut self, quad_segs: i32) {
        self.quadrant_segments = quad_segs;
    }

    /// Computes the maximum distance error due to approximating a quarter-circle with
    /// `quad_segs` segments (`BufferParameters::bufferDistanceError`).
    #[inline]
    pub fn buffer_distance_error(quad_segs: i32) -> f64 {
        let alpha = Angle::PI_OVER_2 / f64::from(quad_segs);
        1.0 - (alpha / 2.0).cos()
    }

    /// Gets the end cap style (`BufferParameters::getEndCapStyle`).
    #[inline]
    pub const fn end_cap_style(&self) -> EndCapStyle {
        self.end_cap_style
    }

    /// Sets the end cap style (`BufferParameters::setEndCapStyle`).
    #[inline]
    pub fn set_end_cap_style(&mut self, style: EndCapStyle) {
        self.end_cap_style = style;
    }

    /// Gets the join style (`BufferParameters::getJoinStyle`).
    #[inline]
    pub const fn join_style(&self) -> JoinStyle {
        self.join_style
    }

    /// Sets the join style for outside (reflex) corners (`BufferParameters::setJoinStyle`).
    #[inline]
    pub fn set_join_style(&mut self, style: JoinStyle) {
        self.join_style = style;
    }

    /// Gets the mitre ratio limit (`BufferParameters::getMitreLimit`).
    #[inline]
    pub const fn mitre_limit(&self) -> f64 {
        self.mitre_limit
    }

    /// Sets the limit on the mitre ratio used for sharp corners (`BufferParameters::setMitreLimit`).
    #[inline]
    pub fn set_mitre_limit(&mut self, limit: f64) {
        self.mitre_limit = limit;
    }

    /// Sets whether the computed buffer should be single-sided (`BufferParameters::setSingleSided`).
    #[inline]
    pub fn set_single_sided(&mut self, is_single_sided: bool) {
        self.is_single_sided = is_single_sided;
    }

    /// Tests whether the buffer is to be generated on a single side only
    /// (`BufferParameters::isSingleSided`).
    #[inline]
    #[must_use]
    pub const fn is_single_sided(&self) -> bool {
        self.is_single_sided
    }

    /// Builder-style setter for `quadrant_segments`.
    #[inline]
    #[must_use]
    pub const fn with_quadrant_segments(mut self, quad_segs: i32) -> Self {
        self.quadrant_segments = quad_segs;
        self
    }

    /// Builder-style setter for `end_cap_style`.
    #[inline]
    #[must_use]
    pub const fn with_end_cap_style(mut self, style: EndCapStyle) -> Self {
        self.end_cap_style = style;
        self
    }

    /// Builder-style setter for `join_style`.
    #[inline]
    #[must_use]
    pub const fn with_join_style(mut self, style: JoinStyle) -> Self {
        self.join_style = style;
        self
    }

    /// Builder-style setter for `mitre_limit`.
    #[inline]
    #[must_use]
    pub const fn with_mitre_limit(mut self, limit: f64) -> Self {
        self.mitre_limit = limit;
        self
    }

    /// Builder-style setter for `is_single_sided`.
    #[inline]
    #[must_use]
    pub const fn with_single_sided(mut self, single_sided: bool) -> Self {
        self.is_single_sided = single_sided;
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_and_constructors() {
        let def = BufferParameters::default();
        assert_eq!(def.quadrant_segments(), 8);
        assert_eq!(def.end_cap_style(), EndCapStyle::Round);
        assert_eq!(def.join_style(), JoinStyle::Round);
        assert_eq!(def.mitre_limit(), 5.0);
        assert!(!def.is_single_sided());

        let qs = BufferParameters::new().with_quadrant_segments(12);
        assert_eq!(qs.quadrant_segments(), 12);
        assert_eq!(qs.end_cap_style(), EndCapStyle::Round);

        let cap = BufferParameters::with_quadrant_segments_and_cap(4, EndCapStyle::Square);
        assert_eq!(cap.quadrant_segments(), 4);
        assert_eq!(cap.end_cap_style(), EndCapStyle::Square);
        assert_eq!(cap.join_style(), JoinStyle::Round);

        let full = BufferParameters::with_params(16, EndCapStyle::Flat, JoinStyle::Mitre, 2.5);
        assert_eq!(full.quadrant_segments(), 16);
        assert_eq!(full.end_cap_style(), EndCapStyle::Flat);
        assert_eq!(full.join_style(), JoinStyle::Mitre);
        assert_eq!(full.mitre_limit(), 2.5);
        assert!(!full.is_single_sided());
    }

    #[test]
    fn setters_enums_and_distance_error() {
        let mut p = BufferParameters::new();
        p.set_quadrant_segments(0);
        p.set_end_cap_style(EndCapStyle::Flat);
        p.set_join_style(JoinStyle::Bevel);
        p.set_mitre_limit(3.25);
        p.set_single_sided(true);
        assert_eq!(p.quadrant_segments(), 0);
        assert_eq!(p.end_cap_style(), EndCapStyle::Flat);
        assert_eq!(p.join_style(), JoinStyle::Bevel);
        assert_eq!(p.mitre_limit(), 3.25);
        assert!(p.is_single_sided());

        assert_eq!(EndCapStyle::from_i32(1), Some(EndCapStyle::Round));
        assert_eq!(EndCapStyle::from_i32(2), Some(EndCapStyle::Flat));
        assert_eq!(EndCapStyle::from_i32(3), Some(EndCapStyle::Square));
        assert_eq!(EndCapStyle::from_i32(0), None);
        assert_eq!(EndCapStyle::Square.as_i32(), 3);

        assert_eq!(JoinStyle::from_i32(1), Some(JoinStyle::Round));
        assert_eq!(JoinStyle::from_i32(2), Some(JoinStyle::Mitre));
        assert_eq!(JoinStyle::from_i32(3), Some(JoinStyle::Bevel));
        assert_eq!(JoinStyle::from_i32(4), None);
        assert_eq!(JoinStyle::Mitre.as_i32(), 2);

        let err8 = BufferParameters::buffer_distance_error(8);
        assert!(err8 > 0.0 && err8 < 0.02);
        let err12 = BufferParameters::buffer_distance_error(12);
        assert!(err12 > 0.0 && err12 < 0.01);
        let err18 = BufferParameters::buffer_distance_error(18);
        assert!(err18 > 0.0 && err18 < 0.001);
    }
}
