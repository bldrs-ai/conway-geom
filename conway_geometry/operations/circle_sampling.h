/*
 * How many samples an AP214 edge circle gets, once its chord sag is capped
 * (bldrs-ai/conway#736).
 *
 * getAP214Circle samples every arc with at most CIRCLE_SEGMENTS_MEDIUM (24)
 * points, whatever the arc's sweep and radius: a quarter arc gets 3.75 degree
 * chords, a full circle 15.65. On a large circle that is a large chord sag in
 * absolute terms - nist_ftc_11's 28.5 mm circles sag about 0.25 mm between samples
 * - and a face narrower than that sag cannot be meshed against the polyline
 * at all: ftc_11's fillet torus #1198, 0.124 mm wide round a 0.1 mm tube,
 * came out 71.14 mm2 for a face OCCT measures at 22.12.
 *
 * The STEP front end passes `maxSag`, a small fraction of the extent of the
 * representation the edge belongs to, and the arc is densified until its
 * chord sag is at most that. Both faces that share an edge belong to the same
 * representation, so they get the same cap and the same polyline: the mesh
 * stays closed. Densify only - never fewer samples than the legacy count - so
 * a zero, negative or non-finite cap (every IFC caller, which never sets it)
 * is exactly the legacy count.
 */

#pragma once

#include <algorithm>
#include <cmath>

namespace conway::geometry {

/**
 * Most samples a capped arc may take. A guard against a cap far below the
 * arc's own scale (a degenerate extent), not a density anyone should reach:
 * 1024 points round a full circle is a 0.35 degree chord.
 */
constexpr int MAX_SAG_CAPPED_CIRCLE_POINTS = 1024;

/**
 * The sample count for an arc of `radius` sweeping `sweepRadians`, given the
 * count the legacy rule chose and a cap on chord sag.
 *
 * Counts are POINTS spanning the sweep, as getAP214Circle's sampling loop
 * reads them: `points` samples make `points - 1` chords.
 *
 * @param legacyPoints The count the legacy rule chose.
 * @param radius The arc's radius (its larger semi-axis), in model units.
 * @param sweepRadians The arc's sweep; its sign is ignored.
 * @param maxSag The largest chord sag allowed, in model units. Zero,
 *   negative or non-finite means "no cap".
 * @return At least `legacyPoints`; more only when a chord of the legacy count
 *   sags further than `maxSag`.
 */
inline int sagCappedCirclePoints(
    int legacyPoints,
    double radius,
    double sweepRadians,
    double maxSag ) {

  radius       = std::abs( radius );
  sweepRadians = std::abs( sweepRadians );

  if ( !std::isfinite( maxSag ) || !( maxSag > 0.0 ) ||
       !std::isfinite( radius ) || !std::isfinite( sweepRadians ) ||
       radius <= maxSag || sweepRadians == 0.0 ) {
    return legacyPoints;
  }

  // The widest chord angle whose sag, radius * (1 - cos(angle / 2)), is
  // still within the cap. 4 asin(sqrt(s / 2r)) is 2 acos(1 - s / r) written
  // without the cancellation: once s / r drops below about half machine
  // epsilon, 1 - s / r rounds to 1 and the acos form returns 0.
  const double chordAngle =
    4.0 * std::asin( std::sqrt( maxSag / ( 2.0 * radius ) ) );

  // A positive cap so far below the radius that even this underflows asks
  // for more samples than any arc may have: the ceiling, never the legacy
  // count - a tighter cap must not give fewer points than a looser one.
  if ( !std::isfinite( chordAngle ) || !( chordAngle > 0.0 ) ) {
    return std::max( legacyPoints, MAX_SAG_CAPPED_CIRCLE_POINTS );
  }

  // The 1e-9 keeps an exact multiple from rounding up to one chord more.
  const double chords = std::ceil( sweepRadians / chordAngle - 1e-9 );

  const int needed =
    chords >= static_cast< double >( MAX_SAG_CAPPED_CIRCLE_POINTS ) ?
      MAX_SAG_CAPPED_CIRCLE_POINTS :
      static_cast< int >( chords ) + 1;

  return std::max( legacyPoints, needed );
}

}  // namespace conway::geometry
