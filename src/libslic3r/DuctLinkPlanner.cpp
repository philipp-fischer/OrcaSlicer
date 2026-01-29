#include "DuctLinkPlanner.hpp"

#include "ClipperUtils.hpp"
#include "Circle.hpp"

#include <algorithm>
#include <cmath>
#include <random>

namespace Slic3r {

namespace {

static uint64_t hash_combine_u64(uint64_t seed, uint64_t v)
{
    // boost::hash_combine-like.
    return seed ^ (v + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2));
}

static Point to_point_rounded(const Vec2d &v)
{
    return Point(coord_t(std::llround(v(0))), coord_t(std::llround(v(1))));
}

static std::optional<DuctHole2D> make_random_edge_hole(const Polygon &island_contour,
                                                       int            layer_id,
                                                       size_t         island_idx,
                                                       double         hole_diameter_mm,
                                                       double         hole_edge_gap_mm)
{
    if (!island_contour.is_valid())
        return std::nullopt;
    if (hole_diameter_mm <= 0.0)
        return std::nullopt;
    if (hole_edge_gap_mm < 0.0)
        hole_edge_gap_mm = 0.0;

    const double hole_radius_mm = 0.5 * hole_diameter_mm;
    if (hole_radius_mm <= 0.0)
        return std::nullopt;

    const double center_offset_mm = hole_edge_gap_mm + hole_radius_mm;
    if (center_offset_mm <= 0.0)
        return std::nullopt;

    const coord_t hole_radius_scaled = coord_t(scale_(hole_radius_mm));

    // Circle resolution: keep small but not too coarse for tiny holes.
    const double circle_error = std::min<double>(scale_(0.02), 0.25 * double(hole_radius_scaled));
    Polygon      circle       = make_circle(hole_radius_scaled, circle_error);

    const size_t n = island_contour.points.size();
    if (n < 3)
        return std::nullopt;

    uint64_t seed = 0;
    seed          = hash_combine_u64(seed, uint64_t(layer_id));
    seed          = hash_combine_u64(seed, uint64_t(island_idx));
    // Add a stable geometric signature.
    seed          = hash_combine_u64(seed, uint64_t(island_contour.first_point()(0)));
    seed          = hash_combine_u64(seed, uint64_t(island_contour.first_point()(1)));
    seed          = hash_combine_u64(seed, uint64_t(std::llround(island_contour.area())));

    std::mt19937 rng{static_cast<uint32_t>(seed)};
    std::uniform_int_distribution<size_t> pick_edge(0, n - 1);
    const size_t start_edge = pick_edge(rng);

    const bool   contour_ccw          = island_contour.is_counter_clockwise();
    const double center_offset_scaled = double(scale_(center_offset_mm));

    for (size_t attempt = 0; attempt < n; ++attempt) {
        const size_t i = (start_edge + attempt) % n;
        const Point  a = island_contour.points[i];
        const Point  b = island_contour.points[(i + 1) % n];

        const Vec2d  v = (b - a).cast<double>();
        const double v_len = v.norm();
        if (v_len < 1.0)
            continue;

        // Left normal to the directed edge.
        // For a CCW contour, the left side of each directed edge points inward.
        Vec2d nL(-v(1), v(0));
        const double n_len = nL.norm();
        if (n_len < 1e-9)
            continue;
        nL /= n_len;
        if (!contour_ccw)
            nL = -nL;

        const Vec2d mid    = (a.cast<double>() + b.cast<double>()) * 0.5;
        const Vec2d center = mid + nL * center_offset_scaled;
        const Point center_pt = to_point_rounded(center);

        Polygon candidate = circle;
        candidate.translate(center_pt);

        bool ok = true;
        for (const Point &p : candidate.points) {
            if (!island_contour.contains(p)) {
                ok = false;
                break;
            }
        }
        if (!ok)
            continue;

        ExPolygons hole_area;
        hole_area.emplace_back(ExPolygon(candidate));

        DuctHole2D hole;
        hole.layer_id   = layer_id;
        hole.island_idx = island_idx;
        hole.center     = center_pt;
        hole.radius     = hole_radius_scaled;
        hole.hole_area  = std::move(hole_area);
        return hole;
    }

    return std::nullopt;
}

} // namespace

DuctLinkPlan DuctLinkPlanner::build_random_edge_holes(const LayerPtrs &layers,
                                                      const PrintRegionConfig &region_config,
                                                      const PrintObjectConfig & /*object_config*/,
                                                      const PrintConfig & /*print_config*/)
{
    DuctLinkPlan plan;
    // IMPORTANT: Layer::id() is not guaranteed to match the index inside PrintObject::m_layers
    // (it may be offset by raft layers). Index the plan by layer_id to keep lookup stable.
    int max_layer_id = -1;
    for (const Layer *layer : layers) {
        if (layer != nullptr)
            max_layer_id = std::max(max_layer_id, int(layer->id()));
    }
    plan.holes_by_layer.resize(max_layer_id >= 0 ? size_t(max_layer_id + 1) : 0);

    if (!region_config.random_edge_hole_enable)
        return plan;

    const double hole_diameter_mm = region_config.random_edge_hole_diameter.value;
    const double hole_edge_gap_mm = region_config.random_edge_hole_edge_gap.value;

    uint64_t next_id = 1;

    for (size_t layer_idx = 0; layer_idx < layers.size(); ++layer_idx) {
        const Layer *layer = layers[layer_idx];
        if (layer == nullptr)
            continue;

        const int layer_id = int(layer->id());
        const ExPolygons &islands = layer->lslices;

        for (size_t island_idx = 0; island_idx < islands.size(); ++island_idx) {
            Polygon ref_contour = islands[island_idx].contour;
            ref_contour.make_counter_clockwise();

            auto hole = make_random_edge_hole(ref_contour, layer_id, island_idx, hole_diameter_mm, hole_edge_gap_mm);
            if (!hole)
                continue;

            // One DuctLink per hole for now (single-layer). This scaffolds multi-layer ducts later.
            DuctLink link;
            link.id          = next_id++;
            link.start_layer = layer_id;
            link.end_layer   = layer_id;
            link.holes.push_back(*hole);
            plan.links.emplace_back(std::move(link));

            if (layer_id >= 0 && size_t(layer_id) < plan.holes_by_layer.size())
                plan.holes_by_layer[size_t(layer_id)].push_back(std::move(*hole));
        }
    }

    return plan;
}

} // namespace Slic3r

