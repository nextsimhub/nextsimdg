/*!
 * @author  Tim Spain <timothy.spain@nersc.no>
 */

#include "include/ConfigOutput.hpp"
#include "include/FileCallbackCloser.hpp"
#include "include/IDynamics.hpp"
#include "include/Logged.hpp"
#include "include/ModelArrayAccessor.hpp"
#include "include/StructureFactory.hpp"

#include <cmath>
#include <regex>
#include <sstream>

namespace Nextsim {

const std::string ConfigOutput::all = "ALL";
const std::string ConfigOutput::defaultLastOutput = "0000-01-01T00:00:00Z";

static const std::regex ncSuffix(".nc$");

static const std::string pfx = "ConfigOutput";
static const std::string periodKey = pfx + ".period";
static const std::string snapshotKey = pfx + ".snapshots";
static const std::string startKey = pfx + ".start";
static const std::string fieldNamesKey = pfx + ".field_names";
static const std::string fileNameKey = pfx + ".filename";
static const std::string orientationKey = pfx + ".vector_orientation";

// Access the model.start key. There's no clean way of getting this from Model, I think.
static const std::string modelStartKey = "model.start";

static const std::map<int, std::string> keyMap = {
    { ConfigOutput::PERIOD_KEY, periodKey },
    { ConfigOutput::START_KEY, startKey },
    { ConfigOutput::SNAPSHOT_KEY, snapshotKey },
    { ConfigOutput::FIELDNAMES_KEY, fieldNamesKey },
    { ConfigOutput::FILENAME_KEY, fileNameKey },
    { ConfigOutput::ORIENTATION_KEY, orientationKey },
};

ConfigOutput::ConfigOutput()
    : IDiagnosticOutput()
    , m_filePrefix()
    , outputPeriod()
    , firstOutput(true)
    , everyTS(false)
    , outputAllTheFields(false)
    , lastOutput(defaultLastOutput)
    , fieldsForOutput()
    , currentFileName()
    , snapshots(false)
    , resetState(true)
{
}

ConfigurationHelp::HelpMap& ConfigOutput::getHelpText(HelpMap& map, bool getAll)
{
    map[pfx] = {
        { periodKey, ConfigType::STRING, {}, "", "", "Time between samples of the output data." },
        { startKey, ConfigType::STRING, {}, "model.start", "",
            "Date at which to start outputting data." },
        { snapshotKey, ConfigType::BOOLEAN, { "true", "false" }, "false", "",
            "Output snapshots. Otherwise, output-period averages are output." },
        { fieldNamesKey, ConfigType::STRING, {}, "ALL", "",
            "Comma separated, space free list of fields to be output. "
            "The special value \""
                + all + "\" will output all available fields." },
        { fileNameKey, ConfigType::STRING, {}, "", "",
            "Filename pattern for the output diagnostic files. Date and time elements can be "
            "included as in std::put_time()." },
        { orientationKey, ConfigType::STRING, { "grid", "east_north", "native" }, "grid", "",
            "The orientation of the vectors in the output." },
    };
    return map;
}

ConfigurationHelp::HelpMap& ConfigOutput::getHelpRecursive(HelpMap& map, bool getAll)
{
    getHelpText(map, getAll);
    return map;
}
void ConfigOutput::configure()
{
    std::string periodString = Configured::getConfiguration(keyMap.at(PERIOD_KEY), std::string(""));
    if (periodString.empty()) {
        everyTS = true;
    } else {
        outputPeriod.parse(periodString);
    }
    std::string startString = Configured::getConfiguration(keyMap.at(START_KEY), std::string(""));
    if (startString.empty()) {
        startString = Configured::getConfiguration(modelStartKey, std::string(""));
        if (startString.empty())
            // If you start the model before 1st January year 0, tough.
            lastOutput.parse(defaultLastOutput);
    } else {
        lastOutput.parse(startString);
        if (!everyTS) {
            lastOutput -= outputPeriod;
        }
    }

    snapshots = Configured::getConfiguration(keyMap.at(SNAPSHOT_KEY), false);

    std::string outputFields
        = Configured::getConfiguration(keyMap.at(FIELDNAMES_KEY), std::string(""));
    if (outputFields == all || outputFields.empty()) { // Output *all* the fields?
        outputAllTheFields = true; // Output all the fields!
    } else {
        std::istringstream fieldStream;
        fieldStream.str(outputFields);
        for (std::string line; std::getline(fieldStream, line, ',');) {
            fieldsForOutput.insert(line);
        }
        // Check the inputs
        for (const std::string& fieldName : fieldsForOutput)
            if (externalNames.count(fieldName) == 0)
                Logged::warning(
                    "ConfigOutput: No field with the name \"" + fieldName + "\" was found.");
    }

    // Fill the reverse lookup table between external and internal names
    for (const auto& [external, internal] : externalNames) {
        if (!reverseExternalNames.count(internal)) {
            reverseExternalNames[internal] = external;
        }
    }

    std::string rawFileName = Configured::getConfiguration(fileNameKey, m_filePrefix);
    // Strip any ".nc" suffix from the end of the configured value.
    std::smatch match;
    std::regex_search(rawFileName, match, ncSuffix);
    m_filePrefix = match.empty() ? rawFileName : match.prefix();
}

void ConfigOutput::setData(const TimePoint& modelStart)
{
    // Set the lastOutput time to the model start if the default value has not yet been replaced.
    if (lastOutput == TimePoint(defaultLastOutput)) {
        lastOutput = modelStart;
    }

    // Prep vector rotator
    const auto& meta = ModelMetadata::getInstance();
    ModelState state;
    meta.affixCoordinates(state);

    // Check if we're on a spherical grid. If not, then the orientation must be "native".
    std::string orientationStr;
    if (IDynamics::checkSpherical(state.data)) {
        orientationStr
            = Configured::getConfiguration(keyMap.at(ORIENTATION_KEY), std::string("grid"));
    } else {
        orientationStr = "native";
    }

    if (orientationStr == "native") {
        rotator = std::make_unique<VectorRotator>(state.data.at(coordsName).dimensions());
    } else if (orientationStr == "grid") {
        rotator = std::make_unique<VectorRotator>(state, VectorRotator::Orientation::GRID);
    } else if (orientationStr == "east_north") {
        rotator = std::make_unique<VectorRotator>(state, VectorRotator::Orientation::EAST_NORTH);
    } else {
        throw std::invalid_argument("ConfigOutput::configure: Invalid vector orientation: "
            + orientationStr + ". Valid options are 'grid', 'east_north', or 'native'.\n");
    }
}

void ConfigOutput::outputState(const ModelState& diagState)
{
    const auto& meta = ModelMetadata::getInstance();

    FloatType averagingFactor = meta.stepLength().seconds() / outputPeriod.seconds();
    if (snapshots || everyTS) {
        averagingFactor = 1.0;
        state = { {}, diagState.config };
    }
    const auto storeData = ModelArrayAccessorBase<>::getAll(getStore());

    auto addToState = [averagingFactor](const std::string& name, ModelState& state,
                          const ModelArray& modelArray) -> void {
        if (state.data.count(name) == 0) {
            state.data[name] = ModelArray(ModelArray::Type::H);
            state.data.at(name).reinitialize();
        }
        auto& stateAlias = state.data.at(name);
#pragma omp parallel for
        for (size_t i = 0; i < stateAlias.size(); ++i) {
            stateAlias[i] += modelArray.component(0)[i] * averagingFactor;
        }
    };

    // Output every entry in storeData, as either its external name if
    // defined, or as its internal name.
    for (const auto& [internalName, arrayRef] : storeData) {
        const std::string* outputName = nullptr;
        if (reverseExternalNames.count(internalName)) {
            const auto& externalName = reverseExternalNames.at(internalName);
            if (outputAllTheFields || fieldsForOutput.count(externalName)) {
                outputName = &externalName;
            }
        } else if (outputAllTheFields) {
            outputName = &internalName;
        }

        if (outputName) {
            const ModelArray& modelArray = arrayRef.getHostRO();
            if (modelArray.trueSize()) {
                addToState(*outputName, state, modelArray);
            }
        }
    }

    auto isInStoreData = [&](const std::string& key) {
        if (externalNames.count(key)) {
            return storeData.count(externalNames.at(key)) > 0;
        }
        return storeData.count(key) > 0;
    };

    // Filter owned data in the passed state by the field names for output
    for (const auto& [key, array] : diagState.data) {
        if (!isInStoreData(key) && fieldsForOutput.count(key) > 0) {
            addToState(key, state, array);
        }
    }

    // Resolve only selected accessor-backed references.
    for (const auto& [key, accessor] : diagState.references) {
        if (diagState.data.count(key) == 0 && !isInStoreData(key)
            && fieldsForOutput.count(key) > 0) {
            addToState(key, state, accessor.getHostRO());
        }
    }

    /*
     * Produce output either:
     *    • on every timestep after the start time initially stored in lastOutput
     *    • whenever the current time is an integer number of time periods from the
     *      last output time.
     */
    if (const Duration timeSinceOutput = meta.time() - lastOutput; timeSinceOutput.seconds() > 0
        && (everyTS || std::fmod(timeSinceOutput.seconds(), outputPeriod.seconds()) == 0.0_ft)) {

        // Open a new file if needed
        if (const std::string newFileName = meta.time().format(m_filePrefix) + ".nc";
            newFileName != currentFileName || currentFileName.empty()) {
            // TODO: Close the file currentFileName
            FileCallbackCloser::close(currentFileName);
            currentFileName = newFileName;
        }

        Logged::info("ConfigOutput: Outputting " + std::to_string(state.data.size()) + " fields to "
            + currentFileName + " at " + meta.time().format() + "\n");
#ifdef USE_XIOS
        // meta.affixCoordinates(state);
        StructureFactory::fileFromState(state, currentFileName, false);
        lastOutput = meta.time();
#else
        // Rotate the vectors first
        for (const auto& [u, v] : vectors) {
            if (state.data.count(u) && state.data.count(v))
                rotator->fromDisplacedPole(state.data.at(u), state.data.at(v));
        }

        // Mask the fields
        for (const auto& [key, arrayRef] : state.data)
            maskInPlace(state.data[key], MissingData::value());

        meta.affixCoordinates(state);
        StructureFactory::fileFromState(state, currentFileName, false);
        lastOutput = meta.time();

        // Reset output state
        state = { .data = {}, .config = diagState.config };
#endif
    }
}

std::string concatenateFields(const std::set<std::string>& strSet)
{
    std::string outStr = "";
    for (auto& str : strSet) {
        outStr += str + ",";
    }
    return outStr;
}

} /* namespace Nextsim */
