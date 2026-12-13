/*!
 * @author  Tim Spain <timothy.spain@nersc.no>
 */

#include "include/PrognosticData.hpp"

#include "include/ConfiguredModule.hpp"
#include "include/ModelMetadata.hpp"
#include "include/StructureFactory.hpp"
#include "include/gridNames.hpp"

namespace Nextsim {
void PrognosticData::writeRestartFile(const std::string& filePath) const
{
    Logged::notice(std::string("  Writing state-based restart file: ") + filePath + '\n');

    ModelState state;
    appendStatePrognostic(state);
    state.materializeReferences();

    auto& meta = ModelMetadata::getInstance();
    meta.affixCoordinates(state);
    state.data[maskName] = oceanMask();

    StructureFactory::fileFromState(state, filePath, true);
}
}
