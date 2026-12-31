//! Overlay (`intersection`, `union`, `difference`) and styled buffering example.
//!
//! Run with:
//! ```sh
//! cargo run --example overlay_and_buffer
//! ```

use geos_rs::{BufferParameters, EndCapStyle, Geometry, GeosResult, JoinStyle};

fn main() -> GeosResult<()> {
    let parcel_a = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
    let parcel_b = Geometry::rectangle(6.0, 4.0, 16.0, 14.0);

    let overlap = parcel_a.intersection(&parcel_b)?;
    let combined = parcel_a.union(&parcel_b)?;
    let remainder = parcel_a.difference(&parcel_b)?;

    println!("Overlap area:   {:.2}", overlap.area());
    println!("Combined area:  {:.2}", combined.area());
    println!("Remainder area: {:.2}", remainder.area());

    let road: Geometry = "LINESTRING (0 0, 10 0, 10 10)".parse()?;
    let corridor = road.buffer_with_params(
        1.5,
        BufferParameters::new()
            .with_quadrant_segments(8)
            .with_end_cap_style(EndCapStyle::Flat)
            .with_join_style(JoinStyle::Mitre),
    )?;
    println!(
        "Road corridor valid={}, area={:.2}",
        corridor.is_valid()?,
        corridor.area()
    );
    Ok(())
}
