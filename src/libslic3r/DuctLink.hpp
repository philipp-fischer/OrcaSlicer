#pragma once

#include "ExPolygon.hpp"
#include "Point.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace Slic3r {

class Polygon;

enum class DuctLinkStatus {
    Active,
    CompletedValid,
    CompletedInvalid,
};

// One 2D hole instance on a specific layer.
struct DuctHole2D
{
    int      layer_id = -1;
    size_t   island_idx = size_t(-1); // index within Layer::lslices at planning time
    Point    center = Point::Zero();  // scaled coordinates
    coord_t  radius = 0;              // scaled radius
    ExPolygons hole_area;             // filled disk area to carve (diff_ex / diff_pl)
};

// One cross-layer link (currently can be single-layer; designed to extend to multi-layer ducts).
class DuctLink
{
public:
    uint64_t id = 0;
    int      start_layer = -1;
    int      end_layer   = -1; // inclusive
    DuctLinkStatus status = DuctLinkStatus::Active;

    // Sparse list: only layers where this link exists are stored.
    // (Do NOT store per-layer optionals: too much memory for many links/layers.)
    std::vector<DuctHole2D> holes;

    bool is_active() const { return status == DuctLinkStatus::Active; }
    bool is_completed() const { return status != DuctLinkStatus::Active; }
    bool is_valid() const { return status == DuctLinkStatus::CompletedValid || status == DuctLinkStatus::Active; }

    const DuctHole2D &last_hole() const { return holes.back(); }
    int last_layer_id() const { return holes.empty() ? -1 : holes.back().layer_id; }

    // Called once per layer. If the duct advances on this layer, returns the newly placed hole.
    // The link updates its own holes/end_layer and may mark itself completed (valid/invalid).
    std::optional<DuctHole2D> advance_on_layer(const ExPolygons               &islands,
                                               int                            layer_id,
                                               int                            duct_layers,
                                               double                         hole_diameter_mm,
                                               double                         hole_edge_gap_mm,
                                               const std::vector<DuctHole2D> &already_placed_this_layer);

    // Called when spawning a new link on a layer at a chosen center point.
    // The link initializes itself (holes/start/end/status) and returns the created hole on success.
    std::optional<DuctHole2D> spawn_first_hole_at(const Polygon &island_contour,
                                                  int            layer_id,
                                                  size_t         island_idx,
                                                  const Point   &center,
                                                  int            duct_layers,
                                                  double         hole_diameter_mm);
};

// Precomputed plan for an object. Must be treated as read-only during perimeter generation.
struct DuctLinkPlan
{
    std::vector<DuctLink>                 links;
    std::vector<std::vector<DuctHole2D>>  holes_by_layer; // fast access for PerimeterGenerator

    const std::vector<DuctHole2D> &holes_for_layer(int layer_id) const
    {
        static const std::vector<DuctHole2D> kEmpty{};
        if (layer_id < 0 || size_t(layer_id) >= holes_by_layer.size())
            return kEmpty;
        return holes_by_layer[size_t(layer_id)];
    }
};

} // namespace Slic3r

