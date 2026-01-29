#pragma once

#include "DuctLink.hpp"
#include "Layer.hpp"
#include "PrintConfig.hpp"

namespace Slic3r {

// Builds a DuctLinkPlan for a PrintObject. Must be run sequentially before perimeters,
// because perimeters are generated in parallel across layers.
class DuctLinkPlanner
{
public:
    static DuctLinkPlan build_random_edge_holes(const LayerPtrs &layers,
                                                const PrintRegionConfig &region_config,
                                                const PrintObjectConfig &object_config,
                                                const PrintConfig &print_config);
};

} // namespace Slic3r

