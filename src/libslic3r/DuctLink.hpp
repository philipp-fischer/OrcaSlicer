#pragma once

#include "ExPolygon.hpp"
#include "Point.hpp"

#include <cstdint>
#include <vector>

namespace Slic3r {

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

    // Sparse list: only layers where this link exists are stored.
    // (Do NOT store per-layer optionals: too much memory for many links/layers.)
    std::vector<DuctHole2D> holes;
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

