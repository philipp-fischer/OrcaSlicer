#include "DuctLinkPlanner.hpp"

#include "Circle.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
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

static std::optional<Point> pick_random_edge_hole_center(const Polygon &island_contour,
                                                         int            layer_id,
                                                         size_t         island_idx,
                                                         double         hole_diameter_mm,
                                                         double         hole_edge_gap_mm,
                                                         uint64_t       seed_salt)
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

    const size_t n = island_contour.points.size();
    if (n < 3)
        return std::nullopt;

    uint64_t seed = 0;
    seed          = hash_combine_u64(seed, uint64_t(layer_id));
    seed          = hash_combine_u64(seed, uint64_t(island_idx));
    seed          = hash_combine_u64(seed, seed_salt);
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

        if (!island_contour.contains(center_pt))
            continue;
        return center_pt;
    }

    return std::nullopt;
}

static uint64_t hash_combine_point(uint64_t seed, const Point &p)
{
    seed = hash_combine_u64(seed, uint64_t(p(0)));
    seed = hash_combine_u64(seed, uint64_t(p(1)));
    return seed;
}

static bool hole_overlaps_any(const Point &center,
                              coord_t      radius,
                              const std::vector<DuctHole2D> &placed,
                              coord_t      extra_clearance)
{
    for (const DuctHole2D &h : placed) {
        const coord_t min_dist  = coord_t(radius + h.radius + extra_clearance);
        const double  min_dist2 = double(min_dist) * double(min_dist);
        const Vec2d d = (h.center - center).cast<double>();
        if (d.squaredNorm() < min_dist2)
            return true;
    }
    return false;
}

static size_t pick_best_island_for_prev_center(const ExPolygons &islands, const Point &prev_center)
{
    // Prefer an island containing the previous center.
    for (size_t i = 0; i < islands.size(); ++i) {
        if (islands[i].contour.contains(prev_center))
            return i;
    }

    // Otherwise pick closest contour by projection distance.
    double best_d2 = std::numeric_limits<double>::infinity();
    size_t best_i  = size_t(-1);
    for (size_t i = 0; i < islands.size(); ++i) {
        const Polygon &c = islands[i].contour;
        if (!c.is_valid())
            continue;
        const Point  proj = c.point_projection(prev_center);
        const Vec2d  d    = (proj - prev_center).cast<double>();
        const double d2   = d.squaredNorm();
        if (d2 < best_d2) {
            best_d2 = d2;
            best_i  = i;
        }
    }
    return best_i;
}

static std::optional<DuctHole2D> extend_hole_to_next_layer(const ExPolygons &islands,
                                                           int              layer_id,
                                                           const DuctHole2D &prev,
                                                           double           hole_diameter_mm,
                                                           double           hole_edge_gap_mm,
                                                           const std::vector<DuctHole2D> &already_placed_this_layer)
{
    if (islands.empty())
        return std::nullopt;

    const size_t island_idx = pick_best_island_for_prev_center(islands, prev.center);
    if (island_idx == size_t(-1) || island_idx >= islands.size())
        return std::nullopt;

    Polygon contour = islands[island_idx].contour;
    contour.make_counter_clockwise();
    if (!contour.is_valid())
        return std::nullopt;

    // Compute desired center by projecting previous center to boundary,
    // then stepping inward by (edge_gap + radius).
    const double hole_radius_mm = 0.5 * hole_diameter_mm;
    const coord_t hole_radius_scaled = coord_t(scale_(hole_radius_mm));
    const double center_offset_scaled = double(scale_(hole_edge_gap_mm + hole_radius_mm));
    if (hole_radius_scaled <= 0 || center_offset_scaled <= 0.0)
        return std::nullopt;

    const Point proj = contour.point_projection(prev.center);

    // Find nearest segment to the projection point to get a stable edge direction.
    const size_t n = contour.points.size();
    if (n < 3)
        return std::nullopt;

    double best_seg_d2 = std::numeric_limits<double>::infinity();
    size_t best_i = 0;
    for (size_t i = 0; i < n; ++i) {
        const Point a = contour.points[i];
        const Point b = contour.points[(i + 1) % n];
        // Distance from proj to segment (a,b) approximated by endpoint projections (cheap):
        // Use point_projection on the 2-point polyline by comparing to endpoints and midpoint.
        const Vec2d pa = (proj - a).cast<double>();
        const Vec2d pb = (proj - b).cast<double>();
        const Vec2d pm = (proj - ((a + b) / 2)).cast<double>();
        const double d2 = std::min({pa.squaredNorm(), pb.squaredNorm(), pm.squaredNorm()});
        if (d2 < best_seg_d2) {
            best_seg_d2 = d2;
            best_i      = i;
        }
    }

    const Point a = contour.points[best_i];
    const Point b = contour.points[(best_i + 1) % n];
    Vec2d v = (b - a).cast<double>();
    const double v_len = v.norm();
    if (v_len < 1e-6)
        return std::nullopt;

    // Left normal points inward for CCW.
    Vec2d nL(-v(1), v(0));
    const double n_len = nL.norm();
    if (n_len < 1e-9)
        return std::nullopt;
    nL /= n_len;

    const Vec2d center = proj.cast<double>() + nL * center_offset_scaled;
    const Point center_pt = to_point_rounded(center);

    // Fast overlap avoidance within the layer.
    const coord_t clearance = coord_t(scale_(0.05)); // tiny extra clearance (0.05mm)
    if (hole_overlaps_any(center_pt, hole_radius_scaled, already_placed_this_layer, clearance))
        return std::nullopt;

    // Reuse circle construction / validation by re-seeding to make circle resolution deterministic.
    // Build a hole via the existing make_random_edge_hole by forcing the same edge each time isn't easy,
    // so reconstruct candidate circle and validate containment like make_random_edge_hole does.
    const double circle_error = std::min<double>(scale_(0.02), 0.25 * double(hole_radius_scaled));
    Polygon circle = make_circle(hole_radius_scaled, circle_error);
    circle.translate(center_pt);

    bool ok = true;
    for (const Point &p : circle.points) {
        if (!contour.contains(p)) {
            ok = false;
            break;
        }
    }
    if (!ok)
        return std::nullopt;

    ExPolygons hole_area;
    hole_area.emplace_back(ExPolygon(circle));

    DuctHole2D hole;
    hole.layer_id   = layer_id;
    hole.island_idx = island_idx;
    hole.center     = center_pt;
    hole.radius     = hole_radius_scaled;
    hole.hole_contour = circle;
    hole.hole_area  = std::move(hole_area);
    return hole;
}

} // namespace

std::optional<DuctHole2D> DuctLink::spawn_first_hole_at(const Polygon &island_contour,
                                                        int            layer_id,
                                                        size_t         island_idx,
                                                        const Point   &center,
                                                        int            duct_layers,
                                                        double         hole_diameter_mm,
                                                        double         layer_height_mm)
{
    if (!this->is_active())
        return std::nullopt;
    if (!this->holes.empty())
        return std::nullopt;
    if (!island_contour.is_valid())
        return std::nullopt;
    if (hole_diameter_mm <= 0.0)
        return std::nullopt;

    const double hole_radius_mm = 0.5 * hole_diameter_mm;
    const coord_t hole_radius_scaled = coord_t(scale_(hole_radius_mm));
    if (hole_radius_scaled <= 0)
        return std::nullopt;

    // Circle resolution: keep small but not too coarse for tiny holes.
    const double circle_error = std::min<double>(scale_(0.02), 0.25 * double(hole_radius_scaled));
    Polygon      circle       = make_circle(hole_radius_scaled, circle_error);
    circle.translate(center);

    // Validate containment (full circle inside island).
    for (const Point &p : circle.points) {
        if (!island_contour.contains(p))
            return std::nullopt;
    }

    ExPolygons hole_area;
    hole_area.emplace_back(ExPolygon(circle));

    DuctHole2D hole;
    hole.layer_id   = layer_id;
    hole.island_idx = island_idx;
    hole.center     = center;
    hole.radius     = hole_radius_scaled;
    hole.layer_height_mm = layer_height_mm;
    hole.is_duct_start_layer = true;
    hole.duct_layer_idx_from_start = 0;
    hole.add_single_hole_wall = false;
    hole.hole_contour = circle;
    hole.hole_area  = std::move(hole_area);

    this->start_layer = layer_id;
    this->end_layer   = layer_id;
    this->holes.push_back(hole);

    return hole;
}

std::optional<DuctHole2D> DuctLink::advance_on_layer(const ExPolygons               &islands,
                                                     int                            layer_id,
                                                     int                            duct_layers,
                                                     double                         hole_diameter_mm,
                                                     double                         hole_edge_gap_mm,
                                                     double                         port_wall_width_mm,
                                                     double                         target_free_inner_diameter_mm,
                                                     double                         injection_overfill_ratio,
                                                     const std::vector<DuctHole2D> &already_placed_this_layer,
                                                     double                         layer_height_mm)
{
    if (!this->is_active())
        return std::nullopt;

    // Only extend one layer at a time.
    if (this->last_layer_id() != layer_id - 1)
        return std::nullopt;

    if (this->holes.empty()) {
        // Should not happen for active links, but keep it safe.
        this->status = DuctLinkStatus::CompletedInvalid;
        return std::nullopt;
    }

    // Phase 1: straight duct section.
    if (int(this->holes.size()) < duct_layers) {
        auto hole = extend_hole_to_next_layer(islands, layer_id, this->last_hole(), hole_diameter_mm, hole_edge_gap_mm, already_placed_this_layer);
        if (!hole) {
            this->status = DuctLinkStatus::CompletedInvalid;
            return std::nullopt;
        }
        hole->layer_height_mm = layer_height_mm;
        hole->add_single_hole_wall = false;

        this->holes.push_back(*hole);
        this->end_layer = layer_id;
        return hole;
    }

    // Phase 2: injection port taper.
    // Stop once the FREE inner diameter reaches the requested target.
    // Note: we are generating a single wall along hole_contour; the printed wall has width, so
    // the free opening is roughly (2 * radius_mm - wall_width_mm). Therefore target radius is:
    //   radius_target = 0.5 * target_inner_diam + 0.5 * wall_width
    const double     kTargetFreeInnerDiameterMm = std::max(0.0, target_free_inner_diameter_mm);
    const double     kOverfillFactor            = std::max(1.0, injection_overfill_ratio);
    const double     wall_width_mm          = std::max(0.0, port_wall_width_mm);
    const double     target_radius_mm       = 0.5 * kTargetFreeInnerDiameterMm + 0.5 * wall_width_mm;

    const double prev_radius_mm = unscale<double>(this->last_hole().radius);
    if (prev_radius_mm <= 0.0 || layer_height_mm <= 0.0) {
        this->status = DuctLinkStatus::CompletedInvalid;
        return std::nullopt;
    }

    double next_radius_mm = prev_radius_mm - layer_height_mm;
    if (next_radius_mm < target_radius_mm)
        next_radius_mm = target_radius_mm;
    if (next_radius_mm > prev_radius_mm)
        next_radius_mm = prev_radius_mm;

    const coord_t next_radius_scaled = coord_t(scale_(next_radius_mm));
    if (next_radius_scaled <= 0) {
        this->status = DuctLinkStatus::CompletedInvalid;
        return std::nullopt;
    }

    if (islands.empty()) {
        this->status = DuctLinkStatus::CompletedInvalid;
        return std::nullopt;
    }

    const size_t island_idx = pick_best_island_for_prev_center(islands, this->last_hole().center);
    if (island_idx == size_t(-1) || island_idx >= islands.size()) {
        this->status = DuctLinkStatus::CompletedInvalid;
        return std::nullopt;
    }

    Polygon contour = islands[island_idx].contour;
    contour.make_counter_clockwise();
    if (!contour.is_valid()) {
        this->status = DuctLinkStatus::CompletedInvalid;
        return std::nullopt;
    }

    // Overlap avoidance within the layer.
    const coord_t clearance = coord_t(scale_(0.05));
    if (hole_overlaps_any(this->last_hole().center, next_radius_scaled, already_placed_this_layer, clearance)) {
        this->status = DuctLinkStatus::CompletedInvalid;
        return std::nullopt;
    }

    const double circle_error = std::min<double>(scale_(0.02), 0.25 * double(next_radius_scaled));
    Polygon      circle       = make_circle(next_radius_scaled, circle_error);
    circle.translate(this->last_hole().center);

    for (const Point &p : circle.points) {
        if (!contour.contains(p)) {
            this->status = DuctLinkStatus::CompletedInvalid;
            return std::nullopt;
        }
    }

    ExPolygons hole_area;
    hole_area.emplace_back(ExPolygon(circle));

    DuctHole2D hole;
    hole.layer_id             = layer_id;
    hole.island_idx           = island_idx;
    hole.center               = this->last_hole().center;
    hole.radius               = next_radius_scaled;
    hole.layer_height_mm      = layer_height_mm;
    hole.duct_layer_idx_from_start = int(this->holes.size());
    hole.add_single_hole_wall = true;
    hole.hole_contour         = circle;
    hole.hole_area            = std::move(hole_area);

    this->holes.push_back(hole);
    this->end_layer = layer_id;

    const bool finished = next_radius_mm <= target_radius_mm + 1e-9;
    if (finished) {
        // Compute injection volume from the planned void volume (straight + taper), then overfill.
        double volume_mm3 = 0.0;
        for (const DuctHole2D &h : this->holes) {
            const double r_mm = unscale<double>(h.radius);
            if (r_mm <= 0.0 || h.layer_height_mm <= 0.0)
                continue;
            volume_mm3 += M_PI * r_mm * r_mm * h.layer_height_mm;
        }
        volume_mm3 *= kOverfillFactor;

        if (!this->injection.has_value()) {
            this->injection = DuctInjectionParams{layer_id, hole.center, volume_mm3};
        }

        this->status = DuctLinkStatus::CompletedValid;
    }

    return hole;
}

DuctLinkPlan DuctLinkPlanner::build_random_edge_holes(const LayerPtrs &layers,
                                                      const PrintRegionConfig &region_config,
                                                      const PrintObjectConfig & /*object_config*/,
                                                      const PrintConfig &print_config)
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
    plan.injections_by_layer.resize(plan.holes_by_layer.size());

    if (!region_config.random_edge_hole_enable)
        return plan;

    const double hole_diameter_mm = region_config.random_edge_hole_diameter.value;
    const double hole_edge_gap_mm = region_config.random_edge_hole_edge_gap.value;
    const int    duct_layers      = std::max(1, region_config.random_edge_hole_duct_layers.value);
    const int    spawn_per_island = std::max(0, region_config.random_edge_hole_duct_spawn_per_island.value);
    const double target_free_inner_diameter_mm = region_config.random_edge_hole_port_inner_diameter.value;
    const double injection_overfill_ratio      = region_config.random_edge_hole_injection_overfill_ratio.value;

    uint64_t next_id = 1;

    // Active link indices into plan.links.
    std::vector<size_t> active_links;

    // Iterate bottom -> top (by increasing layer_id).
    // layers are in increasing order but may be offset; we still use their own id.
    const size_t tool_id_for_width = 0;
    const double nozzle_diameter_mm = (print_config.nozzle_diameter.size() > tool_id_for_width) ? print_config.nozzle_diameter.get_at(tool_id_for_width) : 0.0;
    double port_wall_width_mm = 0.0;
    if (nozzle_diameter_mm > 0.0)
        port_wall_width_mm = region_config.get_abs_value("inner_wall_line_width", nozzle_diameter_mm);
    if (port_wall_width_mm <= 0.0)
        port_wall_width_mm = nozzle_diameter_mm;

    for (size_t layer_idx = 0; layer_idx < layers.size(); ++layer_idx) {
        const Layer *layer = layers[layer_idx];
        if (layer == nullptr)
            continue;

        const int layer_id = int(layer->id());
        const ExPolygons &islands = layer->lslices;

        // Gather per-layer placed list (for overlap checks) from plan.holes_by_layer[layer_id].
        std::vector<DuctHole2D> already_placed;
        if (layer_id >= 0 && size_t(layer_id) < plan.holes_by_layer.size())
            already_placed = plan.holes_by_layer[size_t(layer_id)];

        // 1) Advance active links (they self-complete and report new holes).
        for (size_t ai = 0; ai < active_links.size(); /*increment inside*/) {
            const size_t link_idx = active_links[ai];
            DuctLink &link = plan.links[link_idx];
            if (!link.is_active()) {
                active_links.erase(active_links.begin() + ai);
                continue;
            }
            if (auto hole = link.advance_on_layer(islands, layer_id, duct_layers, hole_diameter_mm, hole_edge_gap_mm,
                                                  port_wall_width_mm, target_free_inner_diameter_mm, injection_overfill_ratio,
                                                  already_placed, layer->height);
                hole) {
                if (layer_id >= 0 && size_t(layer_id) < plan.holes_by_layer.size())
                    plan.holes_by_layer[size_t(layer_id)].push_back(*hole);
                already_placed.push_back(std::move(*hole));
            }

            if (link.injection && !link.injection_registered_in_plan && link.injection->layer_id == layer_id) {
                if (layer_id >= 0 && size_t(layer_id) < plan.injections_by_layer.size())
                    plan.injections_by_layer[size_t(layer_id)].push_back(link_idx);
                link.injection_registered_in_plan = true;
            }

            if (!link.is_active()) {
                active_links.erase(active_links.begin() + ai);
                continue;
            }

            ++ai;
        }

        // 2) Spawn new links per island.
        for (size_t island_idx = 0; island_idx < islands.size(); ++island_idx) {
            Polygon ref_contour = islands[island_idx].contour;
            ref_contour.make_counter_clockwise();

            for (int spawn_idx = 0; spawn_idx < spawn_per_island; ++spawn_idx) {
                // Deterministic multi-spawn: salt the RNG seed by spawn_idx.
                const uint64_t salt = hash_combine_u64(hash_combine_u64(0, uint64_t(spawn_idx)), 0xBADC0FFEEULL);
                auto center = pick_random_edge_hole_center(ref_contour, layer_id, island_idx, hole_diameter_mm, hole_edge_gap_mm, salt);
                if (!center)
                    continue;

                // Avoid overlapping with holes already placed on this layer.
                const coord_t clearance = coord_t(scale_(0.05));
                const coord_t hole_radius_scaled = coord_t(scale_(0.5 * hole_diameter_mm));
                if (hole_overlaps_any(*center, hole_radius_scaled, already_placed, clearance))
                    continue;

                DuctLink link;
                link.id          = next_id++;
                link.status      = DuctLinkStatus::Active;
                auto hole = link.spawn_first_hole_at(ref_contour, layer_id, island_idx, *center, duct_layers, hole_diameter_mm, layer->height);
                if (!hole)
                    continue;

                plan.links.emplace_back(std::move(link));
                const size_t new_link_idx = plan.links.size() - 1;
                if (plan.links[new_link_idx].is_active())
                    active_links.push_back(new_link_idx);

                if (layer_id >= 0 && size_t(layer_id) < plan.holes_by_layer.size())
                    plan.holes_by_layer[size_t(layer_id)].push_back(*hole);
                already_placed.push_back(std::move(*hole));
            }
        }
    }

    // Any links still active at the end (we hit top layers) are considered completed+valid.
    for (size_t link_idx : active_links) {
        if (link_idx < plan.links.size() && plan.links[link_idx].is_active())
            plan.links[link_idx].status = DuctLinkStatus::CompletedValid;
    }

    return plan;
}

} // namespace Slic3r

