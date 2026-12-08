/*!
 * @author  Tom Meltzer <tdm39@cam.ac.uk>
 * @author  Joe Wallwork <jw2423@cam.ac.uk>
 * @author  Adeleke Bankole <ab3191@cam.ac.uk>
 * @brief   XIOS interface implementation
 * @details
 *
 * Implementation of XIOS interface
 *
 * This C++ interface is designed to implement core functionality of XIOS so
 * that it can be used in nextSIM-DG. Run
 * ```sh
 * ./nextsimdg --help-config
 * ```
 * to see the configuration options available for XIOS.
 */
#include <boost/date_time/posix_time/time_parsers.hpp>
#if USE_XIOS

#include "StructureModule/include/ParametricGrid.hpp"
#include "include/Finalizer.hpp"
#include "include/Logged.hpp"
#include "include/Halo.hpp"
#include "include/ModelMPI.hpp"
#include "include/ModelMetadata.hpp"
#include "include/ParallelNetcdfFile.hpp"
#include "include/Xios.hpp"

#include <boost/algorithm/string.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/format.hpp>
#include <boost/format/group.hpp>
#include <context.hpp>
#include <filesystem>
#include <include/xios_c_interface.hpp>
#include <iostream>
#include <mpi.h>
#include <ncDim.h>
#include <ncException.h>
#include <ncFile.h>
#include <ncGroup.h>
#include <ncVar.h>
#include <regex>
#include <string>

#ifndef CGDEGREE
#define CGDEGREE 2 // Define to prevent errors from static analysis tools
#error "CG degree (CGDEGREE) not defined" // But throw an error anyway
#endif

namespace Nextsim {

using Type = ModelArray::Type;

static const std::string xDiagnosticPfx = "XiosDiagnostic";
static const std::map<int, std::string> keyMap = { { Xios::ENABLED_KEY, "xios.enable" },
    { Xios::DIAGNOSTIC_PERIOD_KEY, xDiagnosticPfx + ".period" },
    { Xios::DIAGNOSTIC_FILE_KEY, xDiagnosticPfx + ".filename" },
    // TODO: Avoid having to parse diagnostic fields for XIOS specifically (#981)
    { Xios::DIAGNOSTIC_FIELD_NAMES_KEY, xDiagnosticPfx + ".field_names" },
    { Xios::ERA5_FORCING_FILE_KEY, "ERA5Atmosphere.file" },
    { Xios::TOPAZ_FORCING_FILE_KEY, "TOPAZOcean.file" },
    { Xios::CONFIG_DUMP_FILE_KEY, xDiagnosticPfx + ".context_dump_file" } };

Xios::HelpMap& Xios::getHelpText(HelpMap& map, bool getAll)
{
    map["Xios"] = {
        { keyMap.at(ENABLED_KEY), ConfigType::BOOLEAN, {}, "", "",
            "Boolean option to toggle whether XIOS is enabled in the build. This should not need "
            "to be modifed by the user. Build nextSIM-DG with XIOS support with the CMake argument "
            "-DENABLE_XIOS=ON, passing the path to your XIOS installation with "
            "-Dxios_DIR=/path/to/xios." },
    };
    map["XiosDiagnostic"] = {
        { keyMap.at(DIAGNOSTIC_PERIOD_KEY), ConfigType::STRING, {}, "0", "",
            "The period between diagnostics file outputs expected in a file to be "
            "read, formatted as an ISO8601 duration (P prefix) or number of "
            "seconds. A value of zero assumes no intermediate diagnostics files." },
        { keyMap.at(DIAGNOSTIC_FILE_KEY), ConfigType::STRING, {}, "diagnostic%Y-%m-%dT%H:%M:%SZ.nc",
            "", "The file name to be used for diagnostics." },
        { keyMap.at(DIAGNOSTIC_FIELD_NAMES_KEY), ConfigType::STRING, {}, "", "",
            "Comma-separated list of field names to be read from the diagnostics "
            "file." },
        { keyMap.at(CONFIG_DUMP_FILE_KEY), ConfigType::STRING, {}, "", "",
            "Name of the file to dump full XIOS XML context definition (skipped if empty)" },
    };
    map["ERA5Atmosphere"] = {
        { keyMap.at(ERA5_FORCING_FILE_KEY), ConfigType::STRING, {}, "", "",
            "Path to the processed NetCDF file providing the ERA5 forcings." },
    };
    map["TOPAZOcean"] = {
        { keyMap.at(TOPAZ_FORCING_FILE_KEY), ConfigType::STRING, {}, "", "",
            "Path to the processed NetCDF file providing the TOPAZ forcings." },
    };

    return map;
}

Xios::HelpMap& Xios::getHelpRecursive(HelpMap& map, bool getAll)
{
    getHelpText(map, getAll);
    return map;
}

//! Constructor for the XIOS handler
Xios::Xios()
{
    // Check if XIOS is enabled in the nextSIM-DG configuration
    istringstream(Configured::getConfiguration(keyMap.at(ENABLED_KEY), std::string()))
        >> std::boolalpha >> isEnabled;

    if (isEnabled) {
        configure();
    }
    static bool doneOnce = doOnce();
}

//! Configure XIOS client
void Xios::setupClient()
{
    // Initialize XIOS Server process and store MPI communicator
    nullComm_F = MPI_Comm_c2f(MPI_COMM_NULL);
    cxios_init_client(clientId.c_str(), clientId.length(), &nullComm_F, &clientComm_F);

    // Initialize MPI rank and size
    clientComm = MPI_Comm_f2c(clientComm_F);
    MPI_Comm_rank(clientComm, &mpi_rank);
    MPI_Comm_size(clientComm, &mpi_size);
}

bool Xios::doOnce()
{
    // Register the finalization function here
    Finalizer::registerUnique(finalize);
    return true;
}

//! Destructor
Xios::~Xios() { finalize(); }

//! Close XIOS context definition once xml config has been read and calendar settings updated
void Xios::close_context_definition()
{
    if (isEnabled && contextStatus == DEFINITION_OPEN) {
        setupFiles();

        // Special handling of input fields
        for (int ioType : { INPUT_RESTART, ERA5_FORCING, TOPAZ_FORCING }) {
            if (fileMap.at(ioType).empty()) {
                continue;
            }
            std::set<std::string> fieldIds;
            if (ioType == INPUT_RESTART) {
                fieldIds = inputRestartFieldNames;
            } else if (ioType == ERA5_FORCING) {
                fieldIds = era5ForcingFieldNames;
            } else {
                fieldIds = topazForcingFieldNames;
            }
            for (const std::string& fieldId : fieldIds) {
                const std::string inputFieldId = getFieldIOId(fieldId, ioType);

                // Ensure that base fields have operation type 'instant' if not already defined
                xios::CField* field = getField(fieldId);
                if (!cxios_is_defined_field_operation(field)) {
                    cxios_set_field_operation(field, "instant", strlen("instant"));
                }

                // Check the field types
                if (fieldTypes.count(inputFieldId) == 0) {
                    if (fieldTypes.count(fieldId) > 0) {
                        setFieldType(fieldId, getFieldType(fieldId), ioType);
                    } else {
                        setFieldType(fieldId, Type::H, ioType);
                    }
                }
                const Type& inputType = getFieldType(inputFieldId);
                if (fieldTypes.count(fieldId) == 0) {
                    // Unused base fields still need a field type
                    setFieldType(fieldId, inputType, NOT_READ);
                }
                const Type& baseType = getFieldType(fieldId);
                if (ioType == ERA5_FORCING || ioType == TOPAZ_FORCING) {
                    if (baseType != Type::H && baseType != Type::U && baseType != Type::V) {
                        throw std::runtime_error("Xios: Forcing fields must be treated as HFields");
                    }
                }

                // Set grid references
                setFieldGridRef(fieldId, gridIds[baseType]);
                setFieldGridRef(inputFieldId, gridIds[inputType]);

                if ((inputType == baseType)
                    || (inputType == Type::H && (baseType == Type::U || baseType == Type::V))) {
                    // Link the input field to the base field if their types align
                    // NOTE: Here we assume that the U and V types are duplicates of H. This may not
                    //       be the case in the future.
                    cxios_set_field_field_ref(
                        getField(inputFieldId), fieldId.c_str(), fieldId.length());
                } else if (baseType == Type::DG && inputType == Type::H) {
                    // Record fields read in as HField but treated as DGField
                    inputFieldsToConvert.insert(inputFieldId);
                } else {
                    throw std::runtime_error(
                        "Xios: Inconsistent field types for reading and writing field '" + fieldId
                        + "'");
                }
            }
        }

        // Special handling of output fields
        for (int ioType : { OUTPUT_RESTART, DIAGNOSTIC }) {
            if (fileMap.at(ioType).empty()) {
                continue;
            }
            const std::set<std::string> fieldIds
                = (ioType == OUTPUT_RESTART) ? outputRestartFieldNames : diagnosticFieldNames;
            for (const std::string& fieldId : fieldIds) {

                // Ensure that fields have operation type 'instant' if not already defined
                xios::CField* field = getField(fieldId);
                if (!cxios_is_defined_field_operation(field)) {
                    cxios_set_field_operation(field, "instant", strlen("instant"));
                }

                // Set grid references
                const Type& type = getFieldType(fieldId);
                setFieldGridRef(fieldId, gridIds[type]);
            }
        }

        cxios_context_close_definition();

        if (const std::string filename
            = Configured::getConfiguration(keyMap.at(CONFIG_DUMP_FILE_KEY), std::string());
            !filename.empty()) {
            std::ofstream os(filename);
            dumpXmlContext(os);
            os.close();
        }

        contextStatus = DEFINITION_CLOSED;
    }
}

//! Finalize XIOS context
void Xios::context_finalize()
{
    if (isEnabled) {
        // Close the context definition, if it wasn't already closed
        close_context_definition();

        // Ensure the dimension and variable names are correct in the output files
        postprocessOutputFiles();

        // Finalize the XIOS context
        cxios_context_finalize();
    }
}

//! Finalize XIOS server
void Xios::finalize()
{
    if (isEnabled) {
        cxios_finalize();
    }
    isEnabled = false;
}

/*!
 * Overrides `Configure` method from `Configured`
 *
 * Configure the XIOS server if XIOS is enabled in the settings.
 */
void Xios::configure()
{
    if (isEnabled) {
        parseConfig();
        setupClient();
        setupContext();
        setupCalendar();
    }
}

// Split a string into a set by some delimiter.
std::set<std::string> str2set(const std::string& asStr, const char& delim = ',')
{
    std::set<std::string> asSet;
    if (asStr.length() > 0) {
        const char delim = ',';
        std::istringstream iss(asStr);
        std::string item;
        while (std::getline(iss, item, delim)) {
            asSet.insert(item);
        }
    }
    return asSet;
}

/*!
 * Parse the config and stores the field names for each I/O type.
 */
void Xios::parseConfig()
{
    // TODO: Avoid having to parse diagnostic fields for XIOS specifically (#981)
    diagnosticFieldNames = str2set(
        Configured::getConfiguration(keyMap.at(DIAGNOSTIC_FIELD_NAMES_KEY), std::string()));

    // Ensure the coordinate variables are included in diagnostic files
    if (spherical) {
        if (diagnosticFieldNames.count(longitudeName) == 0) {
            diagnosticFieldNames.insert(longitudeName);
        }
        if (diagnosticFieldNames.count(latitudeName) == 0) {
            diagnosticFieldNames.insert(latitudeName);
        }
    } else {
        if (diagnosticFieldNames.count(xName) == 0) {
            diagnosticFieldNames.insert(xName);
        }
        if (diagnosticFieldNames.count(yName) == 0) {
            diagnosticFieldNames.insert(yName);
        }
    }
}

//! Initialize the XIOS context with ID contextId
void Xios::setupContext()
{
    if (contextStatus != PRE_DEFINITION) {
        throw std::runtime_error("Xios: context was already created");
    }

    // Initialize the XIOS context 'nextSIM-DG'
    cxios_context_initialize(contextId.c_str(), contextId.length(), &clientComm_F);

    // Verify the XIOS context was created properly
    bool exists;
    cxios_context_valid_id(&exists, contextId.c_str(), contextId.length());
    if (!exists) {
        throw std::runtime_error("Xios: context '" + contextId + "' was not created");
    }

    // Verify the XIOS context has been initialized properly
    bool init;
    cxios_context_is_initialized(contextId.c_str(), contextId.length(), &init);
    if (!init) {
        throw std::runtime_error("Xios: context '" + contextId + "' not initialized");
    }

    // Verify the correct context ID is being used
    xios::CContext* context = NULL;
    cxios_context_get_current(&context);
    char cStr[cStrLen];
    cxios_context_get_id(context, cStr, cStrLen);
    if (convertCStrToCppStr(cStr, cStrLen) != contextId) {
        throw std::runtime_error(
            "Xios: current context ID does not match expected ID '" + contextId + "'");
    }

    contextStatus = DEFINITION_OPEN;
}

//! Initialize calendar wrapper for the context
// NOTE: The calendar itself is set up in iodef.xml
void Xios::setupCalendar()
{
    cxios_get_current_calendar_wrapper(&clientCalendar);

    // Set timestep from configuration file
    ModelMetadata& metadata = ModelMetadata::getInstance();
    cxios_set_calendar_wrapper_timestep(
        clientCalendar, convertDurationToXios(metadata.stepLength()));
    cxios_update_calendar_timestep(clientCalendar);

    // Verify the timestep was set correctly
    if (!cxios_is_defined_calendar_wrapper_timestep(clientCalendar)) {
        throw std::runtime_error("Xios: Calendar timestep has not been set");
    }

    // Set start time from configuration file
    setCalendarStart(metadata.startTime());
}

/*!
 * Return datetime as std::string using ISO 8601 format (default).
 *
 * - If `isoFormat` is true  format will be 2023-03-03T17:11:00Z
 * - If `isoFormat` is false format will be 2023-03-03 17:11:00
 *
 * @param XIOS datetime representation
 * @param isoFormat as bool
 * @return corresponding string representation
 */
std::string Xios::convertXiosDatetimeToString(const cxios_date& datetime, const bool isoFormat)
{
    boost::format fmt;
    if (isoFormat) {
        fmt = boost::format("%1$4d-%2$02d-%3$02dT%4$02d:%5$02d:%6$02dZ") % datetime.year
            % datetime.month % datetime.day % datetime.hour % datetime.minute % datetime.second;
    } else {
        fmt = boost::format("%1$4d-%2$02d-%3$02d %4$02d:%5$02d:%6$02d") % datetime.year
            % datetime.month % datetime.day % datetime.hour % datetime.minute % datetime.second;
    }
    return fmt.str();
}

/*!
 * Return std::string in ISO 8601 format (default) as an XIOS datetime object.
 *
 * - If `isoFormat` is true  format will be 2023-03-03T17:11:00Z
 * - If `isoFormat` is false format will be 2023-03-03 17:11:00
 *
 * @param string representation
 * @param isoFormat as bool
 * @return corresponding XIOS datetime representation
 */
cxios_date Xios::convertStringToXiosDatetime(std::string datetimeStr, const bool isoFormat)
{
    if (isoFormat) {
        datetimeStr = datetimeStr.replace(10, 1, " "); // replaces T with a space
        datetimeStr = datetimeStr.replace(19, 1, " "); // replaces Z with a space
    }
    return cxios_date_convert_from_string(datetimeStr.c_str(), datetimeStr.length());
}

/*!
 * Convert a C-string to a C++ `std::string`.
 *
 * @param C-string
 * @param length of C-string
 * @return C++ string version
 */
std::string Xios::convertCStrToCppStr(const char* cStr, int cStrLen)
{
    std::string cppStr(cStr, cStrLen);
    boost::algorithm::trim_right(cppStr);
    return cppStr;
}

/*!
 * Convert an XIOS duration object into a nextSIM-DG one.
 *
 * @param XIOS duration object
 * @return nextSIM-DG version
 */
Duration Xios::convertDurationFromXios(const cxios_duration& duration)
{
    char cStr[cStrLen];
    cxios_duration_convert_to_string(duration, cStr, cStrLen);
    std::string durationStr = convertCStrToCppStr(cStr, cStrLen);
    boost::erase_all(durationStr, "s");
    return Duration(std::stod(durationStr));
}

/*!
 * Convert a nextSIM-DG duration object into an XIOS one.
 *
 * @param nextSIM-DG duration object
 * @return XIOS version
 */
cxios_duration Xios::convertDurationToXios(const Duration& duration)
{
    return cxios_duration({ 0.0, 0.0, 0.0, 0.0, 0.0, duration.seconds() });
}

/*!
 * Set calendar start date
 *
 * @param start date
 */
void Xios::setCalendarStart(const TimePoint& start)
{
    cxios_date datetime = convertStringToXiosDatetime(start.format(), true);
    cxios_set_calendar_wrapper_date_start_date(clientCalendar, datetime);
}

/*!
 * Update XIOS calendar iteration/step number to some value
 *
 * @param Step number to update to
 */
void Xios::setCalendarStep(const int stepNumber) { cxios_update_calendar(stepNumber); }

/*!
 * Increment XIOS' calendar iteration/step number by one.
 */
void Xios::incrementCalendar() { setCalendarStep(getCalendarStep() + 1); }

/*!
 * Get calendar start date
 *
 * @return calendar start date
 */
TimePoint Xios::getCalendarStart()
{
    if (!cxios_is_defined_calendar_wrapper_start_date(clientCalendar)) {
        throw std::runtime_error("Xios: Calendar start date has not been set");
    }
    cxios_date calendar_start;
    cxios_get_calendar_wrapper_date_start_date(clientCalendar, &calendar_start);
    return TimePoint(convertXiosDatetimeToString(calendar_start, true));
}

/*!
 * Get calendar step
 *
 * @return calendar step
 */
int Xios::getCalendarStep() { return clientCalendar->getCalendar()->getStep(); }

/*!
 * Get current calendar date
 *
 * @return current calendar date
 */
TimePoint Xios::getCurrentDate()
{
    cxios_date xiosDate;
    cxios_get_current_date(&xiosDate);
    return TimePoint(convertXiosDatetimeToString(xiosDate, true));
}

/*!
 * Get the axis associated with a given ID
 *
 * @param the axis ID
 * @return a pointer to the XIOS CAxis object
 */
xios::CAxis* Xios::getAxis(const std::string& axisId)
{
    bool exists;
    cxios_axis_valid_id(&exists, axisId.c_str(), axisId.length());
    if (!exists) {
        throw std::runtime_error("Xios: Undefined axis '" + axisId + "'");
    }
    xios::CAxis* axis = NULL;
    cxios_axis_handle_create(&axis, axisId.c_str(), axisId.length());
    if (!axis) {
        throw std::runtime_error("Xios: Null pointer for axis '" + axisId + "'");
    }
    return axis;
}

/*!
 * Get the size of a given axis (the number of global points)
 *
 * @param the axis ID
 * @return size of the corresponding axis
 */
size_t Xios::getAxisSize(const std::string& axisId)
{
    xios::CAxis* axis = getAxis(axisId);
    if (!cxios_is_defined_axis_n_glo(axis)) {
        throw std::runtime_error("Xios: Undefined size for axis '" + axisId + "'");
    }
    int size;
    cxios_get_axis_n_glo(axis, &size);
    return (size_t)size;
}

/*!
 * Get the domain_definition group
 *
 * @return a pointer to the XIOS CDomainGroup object
 */
xios::CDomainGroup* Xios::getDomainGroup()
{
    const std::string groupId = "domain_definition";
    xios::CDomainGroup* group = NULL;
    cxios_domaingroup_handle_create(&group, groupId.c_str(), groupId.length());
    if (!group) {
        throw std::runtime_error("Xios: Null pointer for group 'domain_definition'");
    }
    return group;
}

/*!
 * Get the domain associated with a given ID
 *
 * @return a pointer to the XIOS CDomain object
 */
xios::CDomain* Xios::getDomain(const std::string& domainId)
{
    bool exists;
    cxios_domain_valid_id(&exists, domainId.c_str(), domainId.length());
    if (!exists) {
        throw std::runtime_error("Xios: Undefined domain '" + domainId + "'");
    }
    xios::CDomain* domain = NULL;
    cxios_domain_handle_create(&domain, domainId.c_str(), domainId.length());
    if (!domain) {
        throw std::runtime_error("Xios: Null pointer for domain '" + domainId + "'");
    }
    return domain;
}

/*!
 * @brief   Create XIOS domains associated with each ModelArray type
 *
 * @details This function sets up the XIOS domains for each field type based on the
 *          configuration in the domainIds map and in the ModelMetadata class.
 */
void Xios::setupDomains()
{
    auto& metadata = ModelMetadata::getInstance();

    ModelArray::setNComponents(ModelArray::Type::VERTEX, ModelArray::nCoords);
    ModelArray::setNComponents(ModelArray::Type::DG, getAxisSize("DGAxis"));
    ModelArray::setNComponents(ModelArray::Type::DGSTRESS, getAxisSize("DGSAxis"));
    for (const auto& [type, domainId] : domainIds) {
        bool exists;
        cxios_domain_valid_id(&exists, domainId.c_str(), domainId.length());
        if (exists) {
            continue;
        }

        // Create the domain
        xios::CDomain* domain = NULL;
        cxios_xml_tree_add_domain(getDomainGroup(), &domain, domainId.c_str(), domainId.length());
        if (!domain) {
            throw std::runtime_error("Xios: Null pointer for domain '" + domainId + "'");
        }
        cxios_domain_valid_id(&exists, domainId.c_str(), domainId.length());
        if (!exists) {
            throw std::runtime_error("Xios: Failed to create domain '" + domainId + "'");
        }

        // Set domain type
        const std::string domainType = "rectilinear";
        if (cxios_is_defined_domain_type(domain)) {
            Logged::warning("Xios: Overwriting type for domain '" + domainId + "'");
        }
        cxios_set_domain_type(domain, domainType.c_str(), domainType.length());
        if (!cxios_is_defined_domain_type(domain)) {
            throw std::runtime_error("Xios: Failed to set type for domain '" + domainId + "'");
        }

        // Set domain extents based on model metadata
        size_t counter = 0;
        for (ModelArray::Dimension& dim : ModelArray::typeDimensions[type]) {
            if (counter == 0) {
                const std::string dimName = "x";
                int ni_glo;
                int ni;
                int ibegin;
                if (dim == ModelArray::Dimension::X) {
                    ni_glo = metadata.getGlobalExtentX();
                    ni = metadata.getLocalExtentX();
                    ibegin = metadata.getLocalCornerX();
                } else if (dim == ModelArray::Dimension::XVERTEX) {
                    ni_glo = metadata.getGlobalExtentX() + 1;
                    ni = metadata.getLocalExtentX() + 1;
                    ibegin = metadata.getLocalCornerX();
                } else if (dim == ModelArray::Dimension::XCG) {
                    ni_glo = CGDEGREE * metadata.getGlobalExtentX() + 1;
                    ni = CGDEGREE * metadata.getLocalExtentX() + 1;
                    ibegin = CGDEGREE * metadata.getLocalCornerX();
                } else {
                    throw std::runtime_error(
                        "Xios: Could not set domain extents based on dimension '" + dimName + "'");
                }
                cxios_set_domain_ni_glo(domain, ni_glo);
                if (!cxios_is_defined_domain_ni_glo(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set global x-size for domain '" + domainId + "'");
                }
                cxios_set_domain_ni(domain, ni);
                if (!cxios_is_defined_domain_ni(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set local x-size for domain '" + domainId + "'");
                }
                cxios_set_domain_ibegin(domain, ibegin);
                if (!cxios_is_defined_domain_ibegin(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set local starting x-index for domain '" + domainId + "'");
                }
                std::vector<FloatType> lonvalue;
                for (int i = 0; i < ni; i++) {
                    lonvalue.push_back(ibegin + i);
                }
                cxios_set_domain_lonvalue_1d(domain, lonvalue.data(), &ni);
                if (!cxios_is_defined_domain_lonvalue_1d(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set local x-indices for domain '" + domainId + "'");
                }
                cxios_set_domain_dim_i_name(domain, dimName.c_str(), dimName.length());
                if (!cxios_is_defined_domain_dim_i_name(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set x-coordinate name for domain '" + domainId + "'");
                }
                cxios_set_domain_lon_name(domain, dimName.c_str(), dimName.length());
                if (!cxios_is_defined_domain_lon_name(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set longitude name for domain '" + domainId + "'");
                }
            } else if (counter == 1) {
                const std::string dimName = "y";
                int nj_glo;
                int nj;
                int jbegin;
                if (dim == ModelArray::Dimension::Y) {
                    nj_glo = metadata.getGlobalExtentY();
                    nj = metadata.getLocalExtentY();
                    jbegin = metadata.getLocalCornerY();
                } else if (dim == ModelArray::Dimension::YVERTEX) {
                    nj_glo = metadata.getGlobalExtentY() + 1;
                    nj = metadata.getLocalExtentY() + 1;
                    jbegin = metadata.getLocalCornerY();
                } else if (dim == ModelArray::Dimension::YCG) {
                    nj_glo = CGDEGREE * metadata.getGlobalExtentY() + 1;
                    nj = CGDEGREE * metadata.getLocalExtentY() + 1;
                    jbegin = CGDEGREE * metadata.getLocalCornerY();
                } else {
                    throw std::runtime_error(
                        "Xios: Could not set domain extents based on dimension '" + dimName + "'");
                }
                cxios_set_domain_nj_glo(domain, nj_glo);
                if (!cxios_is_defined_domain_nj_glo(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set global y-size for domain '" + domainId + "'");
                }
                cxios_set_domain_nj(domain, nj);
                if (!cxios_is_defined_domain_nj(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set local y-size for domain '" + domainId + "'");
                }
                cxios_set_domain_jbegin(domain, jbegin);
                if (!cxios_is_defined_domain_jbegin(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set local starting y-index for domain '" + domainId + "'");
                }
                std::vector<FloatType> latvalue;
                for (int j = 0; j < nj; j++) {
                    latvalue.push_back(jbegin + j);
                }
                cxios_set_domain_latvalue_1d(domain, latvalue.data(), &nj);
                if (!cxios_is_defined_domain_latvalue_1d(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set local y-indices for domain '" + domainId + "'");
                }
                cxios_set_domain_dim_j_name(domain, dimName.c_str(), dimName.length());
                if (!cxios_is_defined_domain_dim_j_name(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set y-coordinate name for domain '" + domainId + "'");
                }
                cxios_set_domain_lat_name(domain, dimName.c_str(), dimName.length());
                if (!cxios_is_defined_domain_lat_name(domain)) {
                    throw std::runtime_error(
                        "Xios: Failed to set latitude name for domain '" + domainId + "'");
                }
            } else {
                throw std::runtime_error(
                    "Xios: More than 2 dimensions were associated with a domain.");
            }
            counter++;
        }
    }
}

/*!
 * @brief   Create XIOS grids for each ModelArray type
 *
 * @details This function sets up the XIOS grids for each field type based on the configuration
 *          in the gridIds, axisIds, and domainIds maps.
 */
void Xios::setupGrids()
{
    // Create XIOS grid associated with domain and possibly axis
    for (const auto& [type, gridId] : gridIds) {
        xios::CGrid* grid = getGrid(gridId);
        const std::string& domainId = domainIds[type];
        xios::CDomain* domain = getDomain(domainId);
        cxios_xml_tree_add_domaintogrid(grid, &domain, domainId.c_str(), domainId.length());
    }
}

/*!
 * Get the grid associated with a given ID
 *
 * @param the grid ID
 * @return a pointer to the XIOS CGrid object
 */
xios::CGrid* Xios::getGrid(const std::string& gridId)
{
    bool exists;
    cxios_grid_valid_id(&exists, gridId.c_str(), gridId.length());
    if (!exists) {
        throw std::runtime_error("Xios: Undefined grid '" + gridId + "'");
    }
    xios::CGrid* grid = NULL;
    cxios_grid_handle_create(&grid, gridId.c_str(), gridId.length());
    if (!grid) {
        throw std::runtime_error("Xios: Null pointer for grid '" + gridId + "'");
    }
    return grid;
}

/*!
 * Get the field_definition group
 *
 * @return a pointer to the XIOS CFieldGroup object
 */
xios::CFieldGroup* Xios::getFieldGroup()
{
    const std::string groupId = "field_definition";
    xios::CFieldGroup* group = NULL;
    cxios_fieldgroup_handle_create(&group, groupId.c_str(), groupId.length());
    if (!group) {
        throw std::runtime_error("Xios: Null pointer for group 'field_definition'");
    }
    return group;
}

/*!
 * Get the field associated with a given ID
 *
 * @param the field ID
 * @return a pointer to the XIOS CField object
 */
xios::CField* Xios::getField(const std::string& fieldId)
{
    bool exists;
    cxios_field_valid_id(&exists, fieldId.c_str(), fieldId.length());
    if (!exists) {
        throw std::runtime_error("Xios: Undefined field '" + fieldId + "'");
    }
    xios::CField* field = NULL;
    cxios_field_handle_create(&field, fieldId.c_str(), fieldId.length());
    if (!field) {
        throw std::runtime_error("Xios: Null pointer for field '" + fieldId + "'");
    }
    return field;
}

/*!
 * Create a field with some ID
 *
 * @param  fieldId the field ID
 * @param  fileId the file ID it is associated with
 */
void Xios::createField(const std::string& fieldId, const std::string& fileId)
{
    // Attempt to create the base field (if it doesn't already exist)
    bool exists;
    cxios_field_valid_id(&exists, fieldId.c_str(), fieldId.length());
    if (!exists) {
        xios::CField* baseField = NULL;
        cxios_xml_tree_add_field(getFieldGroup(), &baseField, fieldId.c_str(), fieldId.length());
        if (!baseField) {
            throw std::runtime_error("Xios: Null pointer for base field '" + fieldId + "'");
        }
        cxios_field_valid_id(&exists, fieldId.c_str(), fieldId.length());
        if (!exists) {
            throw std::runtime_error("Xios: Failed to create base field '" + fieldId + "'");
        }

        // Set base field name
        if (cxios_is_defined_field_name(baseField)) {
            Logged::warning("Xios: Overwriting name for base field '" + fieldId + "'");
        }
        cxios_set_field_name(baseField, fieldId.c_str(), fieldId.length());
        if (!cxios_is_defined_field_name(baseField)) {
            throw std::runtime_error("Xios: Failed to set name for field '" + fieldId + "'");
        }
    }

    int ioType = getFileIOType(fileId);
    if (ioType == INPUT_RESTART || ioType == ERA5_FORCING || ioType == TOPAZ_FORCING) {
        // Create an input field and set it's operation type and read access and associate it
        // with the file
        const std::string inputFieldId = createInputField(fieldId, ioType);
        setFieldOperation(inputFieldId, ioType);
        setFieldReadAccess(inputFieldId, true);
        fileAddField(fileId, inputFieldId);
    } else if (ioType == OUTPUT_RESTART || ioType == DIAGNOSTIC) {
        // Set the field operation type and read access and associate the field with the file
        setFieldOperation(fieldId, ioType);
        setFieldReadAccess(fieldId, false);
        fileAddField(fileId, fieldId);
    } else {
        throw std::runtime_error("Xios: Unknown I/O type for field '" + fieldId + "'");
    }
}

/*
 * Set the I/O operation type for a given field.
 *
 * @param  fieldId the field ID
 * @param  ioType the enum for the I/O type
 */
void Xios::setFieldOperation(const std::string& fieldId, const int ioType)
{
    std::string operation;
    if (ioType == INPUT_RESTART) {
        // Restarts are read "once"
        operation = "once";
    } else if (ioType == DIAGNOSTIC) {
        // Diagonstics are averaged over the diagnostic output period
        operation = "average";
    } else {
        // Otherwise, read/write all timesteps without post-processing
        operation = "instant";
    }
    xios::CField* field = getField(fieldId);
    if (cxios_is_defined_field_operation(field)) {
        Logged::warning("Xios: Overwriting operation for field '" + fieldId + "'");
    }
    cxios_set_field_operation(field, operation.c_str(), operation.length());
    if (!cxios_is_defined_field_operation(field)) {
        throw std::runtime_error("Xios: Failed to set operation for field '" + fieldId + "'");
    }
}

/*
 * @brief Get the field's I/O ID.
 *
 * @details The I/O ID is the field ID appended as appropriate if an input.
 * @param fieldId The base field ID
 * @param ioType The I/O type
 * @return The correspondingI/O ID
 */
std::string Xios::getFieldIOId(const std::string& fieldId, const int ioType)
{
    std::string ioFieldId = fieldId;
    if (fieldId.find("_input") != std::string::npos) {
        throw std::runtime_error(
            "Xios::getFieldIOId: fieldId '" + fieldId + "' seems to already be an input field ID");
    }
    if (fieldId.find("_era5") != std::string::npos) {
        throw std::runtime_error("Xios::getFieldIOId: fieldId '" + fieldId
            + "' seems to already be an ERA5 forcing field ID");
    }
    if (fieldId.find("_topaz") != std::string::npos) {
        throw std::runtime_error("Xios::getFieldIOId: fieldId '" + fieldId
            + "' seems to already be an TOPAZ forcing field ID");
    }
    if (ioType == INPUT_RESTART) {
        ioFieldId += "_input";
    } else if (ioType == ERA5_FORCING) {
        ioFieldId += "_era5_forcing";
    } else if (ioType == TOPAZ_FORCING) {
        ioFieldId += "_topaz_forcing";
    }
    return ioFieldId;
}

/*
 * Create an input field for reading.
 *
 * @param   fieldId the base field ID
 * @param   ioType the enum for the I/O type
 * @return  inputFieldId the input field ID
 * @details When reading a field from file, we need to define a separate field that references the
 *          'base' field, but has it's own I/O operation mode and read access properties.
 */
std::string Xios::createInputField(const std::string& fieldId, const int ioType)
{
    if (ioType == OUTPUT_RESTART || ioType == DIAGNOSTIC) {
        throw std::runtime_error("Xios: Input field inconsistent with I/O type");
    } else if (ioType != INPUT_RESTART && ioType != ERA5_FORCING && ioType != TOPAZ_FORCING) {
        throw std::runtime_error("Xios: Unknown I/O type for field '" + fieldId + "'");
    }
    const std::string inputFieldId = getFieldIOId(fieldId, ioType);

    // Check if the input field already exists
    bool exists;
    cxios_field_valid_id(&exists, inputFieldId.c_str(), inputFieldId.length());
    if (exists) {
        throw std::runtime_error("Xios: input field '" + inputFieldId + "' already exists");
    }

    // Attempt to create the input field
    xios::CField* inputField = NULL;
    cxios_xml_tree_add_field(
        getFieldGroup(), &inputField, inputFieldId.c_str(), inputFieldId.length());
    if (!inputField) {
        throw std::runtime_error("Xios: Null pointer for input field '" + inputFieldId + "'");
    }
    cxios_field_valid_id(&exists, inputFieldId.c_str(), inputFieldId.length());
    if (!exists) {
        throw std::runtime_error("Xios: Failed to create input field '" + inputFieldId + "'");
    }

    // Set input field name
    if (cxios_is_defined_field_name(inputField)) {
        Logged::warning("Xios: Overwriting name for input field '" + inputFieldId + "'");
    }
    cxios_set_field_name(inputField, fieldId.c_str(), fieldId.length());
    if (!cxios_is_defined_field_name(inputField)) {
        throw std::runtime_error("Xios: Failed to set name for input field '" + inputFieldId + "'");
    }

    return inputFieldId;
}

/*!
 * Set the grid reference for a field with a given ID
 *
 * @param the field ID
 * @param grid reference to set
 */
void Xios::setFieldGridRef(const std::string& fieldId, const std::string& gridRef)
{
    xios::CField* field = getField(fieldId);
    if (cxios_is_defined_field_grid_ref(field)) {
        Logged::warning("Xios: Overwriting grid reference for field '" + fieldId + "'");
    }
    cxios_set_field_grid_ref(field, gridRef.c_str(), gridRef.length());
    if (!cxios_is_defined_field_grid_ref(field)) {
        throw std::runtime_error("Xios: Failed to set grid reference for field '" + fieldId + "'");
    }
}

/*!
 * Set the read access for a field with a given ID
 *
 * @param the field ID
 * @param read access to set
 */
void Xios::setFieldReadAccess(const std::string& fieldId, const bool& readAccess)
{
    xios::CField* field = getField(fieldId);
    if (cxios_is_defined_field_read_access(field)) {
        Logged::warning("Xios: Overwriting read access for field '" + fieldId + "'");
    }
    cxios_set_field_read_access(field, readAccess);
    if (!cxios_is_defined_field_read_access(field)) {
        throw std::runtime_error("Xios: Failed to set read access for field '" + fieldId + "'");
    }
}

/*!
 * Set the frequency offset for a field with a given ID
 *
 * @param the field ID
 * @param frequency offset to set
 */
void Xios::setFieldFreqOffset(const std::string& fieldId, const Duration& freqOffset)
{
    xios::CField* field = getField(fieldId);
    if (cxios_is_defined_field_freq_offset(field)) {
        Logged::warning("Xios: Overwriting frequency offset for field '" + fieldId + "'");
    }
    cxios_set_field_freq_offset(field, convertDurationToXios(freqOffset));
    if (!cxios_is_defined_field_freq_offset(field)) {
        throw std::runtime_error(
            "Xios: Failed to set frequency offset for field '" + fieldId + "'");
    }
}

/*!
 * Get the read access associated with a field with a given ID
 *
 * @param the field ID
 * @return read access used for the corresponding field
 */
bool Xios::getFieldReadAccess(const std::string& fieldId)
{
    xios::CField* field = getField(fieldId);
    if (!cxios_is_defined_field_read_access(field)) {
        throw std::runtime_error("Xios: Undefined read access for field '" + fieldId + "'");
    }
    bool readAccess;
    cxios_get_field_read_access(field, &readAccess);
    return readAccess;
}

/*!
 * Get the frequency offset associated with a field with a given ID
 *
 * @param the field ID
 * @return frequency offset used for the corresponding field
 */
Duration Xios::getFieldFreqOffset(const std::string& fieldId)
{
    xios::CField* field = getField(fieldId);
    if (!cxios_is_defined_field_freq_offset(field)) {
        throw std::runtime_error("Xios: Undefined frequency offset for field '" + fieldId + "'");
    }
    cxios_duration duration;
    cxios_get_field_freq_offset(field, &duration);
    char cStr[cStrLen];
    cxios_duration_convert_to_string(duration, cStr, cStrLen);
    return convertDurationFromXios(duration);
}

/*!
 * Get the field type associated with a field with a given ID
 *
 * @param the field ID
 * @return ModelArray::Type used for the corresponding field
 */
ModelArray::Type Xios::getFieldType(const std::string& fieldId)
{
    if (fieldTypes.count(fieldId) == 0) {
        throw std::runtime_error("Xios::getFieldType: Field type not set for '" + fieldId + "'");
    }
    return fieldTypes[fieldId];
}

/*!
 * Set the field type associated with a field with a given ID
 *
 * @param fieldId the field ID
 * @param fieldType ModelArray::Type used for the corresponding field
 * @param ioType the enum for the I/O type
 */
void Xios::setFieldType(
    const std::string& fieldId, const ModelArray::Type& fieldType, const int ioType)
{
    const std::string ioFieldId = getFieldIOId(fieldId, ioType);
    if (fieldTypes.count(ioFieldId) > 0) {
        Logged::warning("Xios::setFieldType: Overwriting field type for field '" + ioFieldId + "'");
    }
    fieldTypes[ioFieldId] = fieldType;
}

/*!
 * Set the field type associated with a field to be written as a restart
 *
 * @param fieldId the field ID
 * @param fieldType ModelArray::Type used for the corresponding field
 */
void Xios::setPrognosticFieldType(const std::string& fieldId, const ModelArray::Type& fieldType)
{
    setFieldType(fieldId, fieldType, OUTPUT_RESTART);
    outputRestartFieldNames.insert(fieldId);
}

/*!
 * Set the field type associated with a field to be written as a diagnostic
 *
 * @param fieldId the field ID
 * @param fieldType ModelArray::Type used for the corresponding field
 */
void Xios::setDiagnosticFieldType(const std::string& fieldId, const ModelArray::Type& fieldType)
{
    setFieldType(fieldId, fieldType, DIAGNOSTIC);
}

/*!
 * Get the rank-local degrees of freedom for a given ModelArray.
 *
 * @param modelarray The ModelArray to get DoF information for
 * @return MultiDim vector containing the number of DoFs in each direction
 */
const ModelArray::MultiDim Xios::getFieldLocalDoFs(const ModelArray& modelarray)
{
    const ModelArray::Type& type = modelarray.getType();
    const std::string& domainId = domainIds[type];
    xios::CDomain* domain = getDomain(domainId);
    int ni;
    cxios_get_domain_ni(domain, &ni);
    int nj;
    cxios_get_domain_nj(domain, &nj);
    // TODO: Runtime check against -ve values
    return { static_cast<size_t>(ni), static_cast<size_t>(nj) };
}

/*!
 * @brief   Do an initial read of input files to deduce field dimensions.
 *
 * @details This function will read the dimension information from any NetCDF input files (restarts
 *          and/or forcings) and set dimensions appropriately. It will then set the field type of
 *          each input field.
 */
void Xios::setupFields()
{
    ModelMetadata& metadata = ModelMetadata::getInstance();

    // Set dimensions based on those found in input file
    if (!metadata.initialFileName.empty()) {
        metadata.setDimensionsFromFile(metadata.initialFileName);
    }

    for (const std::string& filename :
        { metadata.initialFileName, era5ForcingFilename, topazForcingFilename }) {
        if (filename.empty()) {
            continue;
        }

        // Create map for field types
        const std::map<std::string, ModelArray::Type> dimensionKeys = {
            { "ydimxdim", ModelArray::Type::H },
            { "y_dimx_dim", ModelArray::Type::H },
            { "ydimxdimdg_comp", ModelArray::Type::DG },
            { "y_dimx_dimdg_comp", ModelArray::Type::DG },
            { "ydimxdimdgstress_comp", ModelArray::Type::DGSTRESS },
            { "y_dimx_dimdgstress_comp", ModelArray::Type::DGSTRESS },
            { "y_cgx_cg", ModelArray::Type::CG },
            { "yvertexxvertexncoords", ModelArray::Type::VERTEX },
            { "y_vertexx_vertexncoords", ModelArray::Type::VERTEX },
        };

        // Determine field types
        int ioType;
        if (filename == metadata.initialFileName) {
            ioType = INPUT_RESTART;
        } else if (filename == era5ForcingFilename) {
            ioType = ERA5_FORCING;
        } else {
            ioType = TOPAZ_FORCING;
        }

        std::set<std::string> configFieldIds;
        auto& modelMPI = ModelMPI::getInstance();
        try {
            netCDF::NcFilePar ncFile(filename, netCDF::NcFile::read, modelMPI.getComm());

            for (auto& [fieldId, var] : ncFile.getVars()) {

                // Determine the type from the dimensions
                std::vector<netCDF::NcDim> varDims = var.getDims();
                std::string dimKey = "";
                for (netCDF::NcDim& dim : varDims) {
                    const std::string name = dim.getName();
                    // Skip the time_counter dim as it's handled differently
                    if (name == "time_counter" || name == "time") {
                        continue;
                    }
                    dimKey += name;
                }

                // Skip invalid dimension keys, otherwise add to the corresponding config section
                if (!dimensionKeys.count(dimKey)) {
                    continue;
                }
                configFieldIds.insert(fieldId);

                // Set the input field type and default the base field type correspondingly
                ModelArray::Type fieldType = dimensionKeys.at(dimKey);
                setFieldType(fieldId, fieldType, ioType);
                if (fieldTypes.count(fieldId) == 0) {
                    setFieldType(fieldId, fieldType, NOT_READ);
                }
            }
            ncFile.close();
        } catch (const netCDF::exceptions::NcException& nce) {
            std::string ncWhat(nce.what());
            ncWhat += ": " + filename;
            throw std::runtime_error(ncWhat);
        }
        if (filename == metadata.initialFileName) {
            inputRestartFieldNames = configFieldIds;
        } else if (filename == era5ForcingFilename) {
            era5ForcingFieldNames = configFieldIds;
        } else {
            topazForcingFieldNames = configFieldIds;
        }
    }

    // Combine all field names into a single set for easier checking later on
    fieldNames = inputRestartFieldNames;
    fieldNames.insert(outputRestartFieldNames.begin(), outputRestartFieldNames.end());
    fieldNames.insert(era5ForcingFieldNames.begin(), era5ForcingFieldNames.end());
    fieldNames.insert(diagnosticFieldNames.begin(), diagnosticFieldNames.end());
}

/*!
 * Get the file_definition group
 *
 * @return a pointer to the XIOS CFileGroup object
 */
xios::CFileGroup* Xios::getFileGroup()
{
    const std::string groupId = "file_definition";
    xios::CFileGroup* group = NULL;
    cxios_filegroup_handle_create(&group, groupId.c_str(), groupId.length());
    if (!group) {
        throw std::runtime_error("Xios: Null pointer for group 'file_definition'");
    }
    return group;
}

/*!
 * Get the file associated with a given ID
 *
 * @param the file ID
 * @return a pointer to the XIOS CFile object
 */
xios::CFile* Xios::getFile(const std::string& fileId)
{
    bool exists;
    cxios_file_valid_id(&exists, fileId.c_str(), fileId.length());
    if (!exists) {
        throw std::runtime_error("Xios: Undefined file '" + fileId + "'");
    }
    xios::CFile* file = NULL;
    cxios_file_handle_create(&file, fileId.c_str(), fileId.length());
    if (!file) {
        throw std::runtime_error("Xios: Null pointer for file '" + fileId + "'");
    }
    return file;
}

int Xios::getFileIOType(const std::string& fileId)
{
    int ioType = -1;
    for (const auto& [ioTypeOther, fileIdOther] : fileMap) {
        if (fileId == fileIdOther) {
            ioType = ioTypeOther;
            break;
        }
    }
    if (ioType == -1) {
        throw std::runtime_error(
            "Xios::createFile: Could not deduce file type for file '" + fileId + "'");
    }
    return ioType;
}

/*!
 * Create a file with some ID
 *
 * @param the file ID
 */
void Xios::createFile(const std::string& fileId)
{
    if (!(fileId == outputFileId || fileId == inputFileId || fileId == diagnosticFileId
            || fileId == era5ForcingFileId || fileId == topazForcingFileId)) {
        throw std::runtime_error("Xios::createFile: Invalid fileId '" + fileId + "'");
    }

    // Create the file
    xios::CFile* file = NULL;
    bool exists;
    cxios_file_valid_id(&exists, fileId.c_str(), fileId.length());
    if (exists) {
        throw std::runtime_error("Xios: File '" + fileId + "' already exists");
    }
    cxios_xml_tree_add_file(getFileGroup(), &file, fileId.c_str(), fileId.length());
    if (!file) {
        throw std::runtime_error("Xios: Null pointer for file '" + fileId + "'");
    }
    cxios_file_valid_id(&exists, fileId.c_str(), fileId.length());
    if (!exists) {
        throw std::runtime_error("Xios: Failed to create file '" + fileId + "'");
    }

    // Set file name
    cxios_set_file_name(file, fileId.c_str(), fileId.length());
    if (!cxios_is_defined_file_name(file)) {
        throw std::runtime_error("Xios: Failed to set name for file '" + fileId + "'");
    }

    // Determine whether the file is configured for reading or writing
    int ioType = getFileIOType(fileId);
    bool readAccess
        = (ioType == INPUT_RESTART || ioType == ERA5_FORCING || ioType == TOPAZ_FORCING);

    // Set the file mode
    std::string fileMode;
    if (readAccess) {
        fileMode = "read";
    } else {
        fileMode = "write";
    }
    if (cxios_is_defined_file_mode(file)) {
        Logged::warning("Xios: Overwriting mode for file '" + fileId + "'");
    }
    cxios_set_file_mode(file, fileMode.c_str(), fileMode.length());
    if (!cxios_is_defined_file_mode(file)) {
        throw std::runtime_error("Xios: Failed to set mode for file '" + fileId + "'");
    }

    // Set the file type to one_file
    const std::string fileType = "one_file";
    if (cxios_is_defined_file_type(file)) {
        Logged::warning("Xios: Overwriting type for file '" + fileId + "'");
    }
    cxios_set_file_type(file, fileType.c_str(), fileType.length());
    if (!cxios_is_defined_file_type(file)) {
        throw std::runtime_error("Xios: Failed to set type for file '" + fileId + "'");
    }

    // Set the file parallel access to collective
    const std::string parAccess = "collective";
    if (cxios_is_defined_file_par_access(file)) {
        Logged::warning("Xios: Overwriting parallel access for file '" + fileId + "'");
    }
    cxios_set_file_par_access(file, parAccess.c_str(), parAccess.length());
    if (!cxios_is_defined_file_par_access(file)) {
        throw std::runtime_error("Xios: Failed to set parallel access for file '" + fileId + "'");
    }

    // Determine the file output frequency
    cxios_duration outputFreq;
    ModelMetadata& metadata = ModelMetadata::getInstance();
    if (ioType == INPUT_RESTART || ioType == OUTPUT_RESTART) {
        outputFreq = convertDurationToXios(metadata.restartPeriod);
    } else {
        std::string periodStr;
        if (ioType == ERA5_FORCING) {
            outputFreq = convertDurationToXios(Duration("P0-0T01:00:00"));
        } else if (ioType == TOPAZ_FORCING) {
            outputFreq = convertDurationToXios(Duration("P0-1T00:00:00"));
        } else {
            periodStr
                = Configured::getConfiguration(keyMap.at(DIAGNOSTIC_PERIOD_KEY), std::string());
            cxios_set_file_split_freq(file, convertDurationToXios(Duration(periodStr)));
            if (periodStr.empty() || periodStr == "0") {
                outputFreq = convertDurationToXios(metadata.runLength());
            } else {
                outputFreq = convertDurationToXios(Duration(periodStr));
            }
        }
    }

    // Set the file output frequency
    if (cxios_is_defined_file_output_freq(file)) {
        Logged::warning("Xios: Overwriting output frequency for file '" + fileId + "'");
    }
    cxios_set_file_output_freq(file, outputFreq);
    if (!cxios_is_defined_file_output_freq(file)) {
        throw std::runtime_error("Xios: Failed to set output frequency for file '" + fileId + "'");
    }

    // Set the file split frequency to coincide with the output frequency for output files
    if (!readAccess) {
        if (cxios_is_defined_file_split_freq(file)) {
            Logged::warning("Xios: Split frequency already set for file '" + fileId + "'");
        }
        cxios_set_file_split_freq(file, outputFreq);
        if (!cxios_is_defined_file_split_freq(file)) {
            throw std::runtime_error(
                "Xios: Failed to set split frequency for file '" + fileId + "'");
        }

        // Set format string for file splitting, converting characters as expected by XIOS
        std::string split_freq_format;
        if (ioType == OUTPUT_RESTART) {
            split_freq_format = outputFormatStr;
        } else {
            split_freq_format = diagnosticFormatStr;
        }
        for (const auto& [from, to] : formatStrMap) {
            auto pos = split_freq_format.find(from);
            if (pos != std::string::npos) {
                split_freq_format.replace(pos, from.length(), to);
            }
        }
        cxios_set_file_split_freq_format(
            file, split_freq_format.c_str(), split_freq_format.length());
        if (!cxios_is_defined_file_split_freq_format(file)) {
            throw std::runtime_error(
                "Xios: Failed to set split frequency format for file '" + fileId + "'");
        }
    }

    // Get the fieldIds
    std::set<std::string> fieldIds;
    if (ioType == INPUT_RESTART) {
        fieldIds = inputRestartFieldNames;
    } else if (ioType == OUTPUT_RESTART) {
        fieldIds = outputRestartFieldNames;
    } else if (ioType == ERA5_FORCING) {
        fieldIds = era5ForcingFieldNames;
    } else if (ioType == TOPAZ_FORCING) {
        fieldIds = topazForcingFieldNames;
    } else if (ioType == DIAGNOSTIC) {
        fieldIds = diagnosticFieldNames;
    }

    // Loop over field_names entries in the config
    for (const std::string& fieldId : fieldIds) {
        createField(fieldId, fileId);
    }
}

/*!
 * Get all field IDs associated with a given file
 *
 * @param the file ID
 * @return all field IDs associated with the file
 */
std::vector<std::string> Xios::fileGetFieldIds(const std::string& fileId)
{
    std::vector<xios::CField*> fields = getFile(fileId)->getAllFields();
    std::vector<std::string> fieldIds(fields.size());
    for (size_t i = 0; i < fields.size(); i++) {
        fieldIds[i] = fields[i]->getId();
    }
    return fieldIds;
}

/*!
 * Associate a field with a file
 *
 * @param the file ID
 * @param the field ID
 */
void Xios::fileAddField(const std::string& fileId, const std::string& fieldId)
{
    xios::CField* field = getField(fieldId);
    cxios_xml_tree_add_fieldtofile(getFile(fileId), &field, fieldId.c_str(), fieldId.length());
}

/*!
 * Set up files based on the configuration.
 */
void Xios::setupFiles()
{
    auto& metadata = ModelMetadata::getInstance();

    // Get restart file IDs from the configuration
    inputFileId = ((std::filesystem::path)metadata.initialFileName).filename().replace_extension();
    outputFileId = ((std::filesystem::path)metadata.finalFileName).filename().replace_extension();
    if (outputFileId.find("%") != std::string::npos) {
        outputFormatStr = outputFileId.substr(outputFileId.find("%"), outputFileId.find(".nc"));
        outputFileId.erase(outputFileId.find("%"), outputFileId.length());
    }
    if (!inputFileId.empty() && inputFileId == outputFileId) {
        throw std::runtime_error("Xios::setupFiles: Input and restart file names must differ.");
    }

    // Get ERA5 forcing file name and ID from the configuration
    era5ForcingFilename
        = Configured::getConfiguration(keyMap.at(ERA5_FORCING_FILE_KEY), std::string());
    era5ForcingFileId = ((std::filesystem::path)era5ForcingFilename).filename().replace_extension();
    if (!era5ForcingFileId.empty()) {
        if (inputFileId == era5ForcingFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: Input and ERA5 forcing file names must differ.");
        }
        if (outputFileId == era5ForcingFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: Restart and ERA5 forcing file names must differ.");
        }
    }

    // Get TOPAZ forcing file name and ID from the configuration
    topazForcingFilename
        = Configured::getConfiguration(keyMap.at(TOPAZ_FORCING_FILE_KEY), std::string());
    topazForcingFileId
        = ((std::filesystem::path)topazForcingFilename).filename().replace_extension();
    if (!topazForcingFileId.empty()) {
        if (inputFileId == topazForcingFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: Input and TOPAZ forcing file names must differ.");
        }
        if (outputFileId == topazForcingFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: Restart and TOPAZ forcing file names must differ.");
        }
        if (era5ForcingFileId == topazForcingFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: ERA5 and TOPAZ forcing file names must differ.");
        }
    }

    // Get diagnostic file name and ID from the configuration
    diagnosticFilename
        = Configured::getConfiguration(keyMap.at(DIAGNOSTIC_FILE_KEY), std::string());
    diagnosticFileId = ((std::filesystem::path)diagnosticFilename).filename().replace_extension();
    if (diagnosticFileId.find("%") != std::string::npos) {
        diagnosticFormatStr
            = diagnosticFileId.substr(diagnosticFileId.find("%"), diagnosticFileId.find(".nc"));
        diagnosticFileId.erase(diagnosticFileId.find("%"), diagnosticFileId.length());
    }
    if (!diagnosticFileId.empty()) {
        if (inputFileId == diagnosticFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: Input and diagnostic file names must differ.");
        }
        if (outputFileId == diagnosticFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: Restart and diagnostic file names must differ.");
        }
        if (era5ForcingFileId == diagnosticFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: ERA5 forcing and diagnostic file names must differ.");
        }
        if (topazForcingFileId == diagnosticFileId) {
            throw std::runtime_error(
                "Xios::setupFiles: TOPAZ forcing and diagnostic file names must differ.");
        }
    }

    // Setup fields before creating files because createFile creates the associated fields
    setupFields();

    // Create files for any non-empty file IDs
    for (const std::string& fileId :
        { outputFileId, inputFileId, diagnosticFileId, era5ForcingFileId, topazForcingFileId }) {
        if (!fileId.empty()) {
            createFile(fileId);
        }
    }
}

/*!
 * @brief   Postprocess output files after the simulation has completed.
 *
 * @details If only a single domain was written to file, rename the x and y dimensions and variables
 *          to x_dim and y_dim, respectively, for compatibility with other model components.
 */
void Xios::postprocessOutputFiles()
{
    // Count how many domains were written out
    int sum = 0;
    for (const auto& [domainId, written] : domainWritten) {
        if (written) {
            sum++;
        }
    }

    // If a single domain was written then modify x and y dimensions and variables in the output
    // files
    if (sum == 1) {

        // Consider both restart files and diagnostic files
        for (std::string fileId : { outputFileId, diagnosticFileId }) {
            if (fileId.empty()) {
                continue;
            }
            bool exists;
            cxios_file_valid_id(&exists, fileId.c_str(), fileId.length());
            if (!exists) {
                continue;
            }

            // Get file output frequency
            xios::CFile* file = getFile(fileId);
            if (!cxios_is_defined_file_output_freq(file)) {
                throw std::runtime_error(
                    "Xios: Undefined output frequency for file '" + fileId + "'");
            }
            cxios_duration duration;
            cxios_get_file_output_freq(file, &duration);
            Duration step = convertDurationFromXios(duration);

            // Deduce the format string
            std::string formatStr;
            if (fileId == outputFileId) {
                formatStr = outputFormatStr;
            } else {
                formatStr = diagnosticFormatStr;
            }

            // Loop over the output window splits
            ModelMetadata& metadata = ModelMetadata::getInstance();
            TimePoint time = metadata.startTime();
            TimePoint endTime = metadata.stopTime();
            while (time < endTime) {

                // Compute the end time of the window, subtracting 1 second to avoid overlap
                TimePoint nextTime = time + step - Duration(1);

                // Generate the filename used by XIOS
                std::string filename = fileId + "_" + time.format(formatStr) + "-"
                    + nextTime.format(formatStr) + ".nc";

                // Increment the time then check if the file exists
                time += step;
                if (!std::filesystem::exists(filename)) {
                    continue;
                }

                // Only allow one MPI rank to modify the file
                if (mpi_rank == 0) {
                    try {
                        // Open the netCDF file for both reading and writing
                        netCDF::NcFile ncFile(filename, netCDF::NcFile::write);

                        // Rename the x and y dimensions with x_dim and y_dim, respectively
                        ncFile.getDim("x").rename("x_dim");
                        ncFile.getDim("y").rename("y_dim");

                        // Rename the x and y variables with x_dim and y_dim, respectively
                        ncFile.getVar("x").rename("x_dim");
                        ncFile.getVar("y").rename("y_dim");

                        // Ensure changes are flushed to disk before closing
                        ncFile.sync();
                    } catch (const netCDF::exceptions::NcException& e) {
                        std::cerr << "Error processing NetCDF file: " << e.what() << std::endl;
                    }
                }
            }
        }
    }
}

/*!
 * Send a field to the XIOS server to be written to file
 *
 * @param field name
 * @param reference to the ModelArray containing the data to be written
 */
void Xios::write(const std::string& fieldId, const ModelArray& modelarray)
{
    if (modelarray.nDimensions() != 2) {
        throw std::invalid_argument("Only ModelArrays of dimension 2 are supported");
    }
    const Type& type = modelarray.getType();
    domainWritten[domainIds[type]] = true;

    // Check the field type
    const Type& expectedType = getFieldType(fieldId);
    if (expectedType != type) {
        throw std::runtime_error(
            "Xios::write: field '" + fieldId + "' does not have the expected type");
    }

    // Create a halo object based on the input array
    Halo halo(modelarray);

    // Copy data into a temporary array without the halo
    ModelArray::DataType tempData;
    tempData.resize(halo.getInnerSize(), modelarray.nComponents());
    halo.getInnerBlock(modelarray.data(), tempData);
    auto& dims = halo.getInnerShape();

    // Write out according to field type
    // Provide dimension information to XIOS so that it can write the ModelArray into the NetCDF
    // file appropriately
    // NOTE: Here we assume that the U and V types are duplicates of H. This may not be the case in
    //       the future.
    if (type == Type::H || type == Type::U || type == Type::V || type == Type::CG) {
        cxios_write_data_k82(
            fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1], -1);
    } else if (type == Type::VERTEX) {
        cxios_write_data_k83(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1],
            ModelArray::size(ModelArray::Dimension::NCOORDS), -1);
    } else if (type == Type::DG) {
        cxios_write_data_k83(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1],
            ModelArray::size(ModelArray::Dimension::DG), -1);
    } else if (type == Type::DGSTRESS) {
        cxios_write_data_k83(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1],
            ModelArray::size(ModelArray::Dimension::DGSTRESS), -1);
    } else {
        throw std::invalid_argument("Only HFields, UFields, VFields, VertexFields, DGFields, "
                                    "DGSFields, and CGFields are supported");
    }
}

/*!
 * Receive field from XIOS server that has been read from file.
 *
 * @param field name
 * @param reference to the ModelArray containing the data to be written
 */
void Xios::read(const std::string& fieldId, ModelArray& modelarray)
{
    if (!getFieldReadAccess(fieldId)) {
        throw std::runtime_error("Xios::read: field '" + fieldId
            + "' is not configured for reading, but is being read from file.");
    };
    if (modelarray.nDimensions() != 2) {
        throw std::invalid_argument("Only ModelArrays of dimension 2 are supported");
    }
    const Type& type = modelarray.getType();
    const Type& expectedType = getFieldType(fieldId);

    // Create a halo object based on the input array
    Halo halo(modelarray);

    // Account for fields to be read in as HField but converted to DGField
    // Other field types should not need converting
    if (inputFieldsToConvert.count(fieldId)) {
        if (expectedType != Type::H) {
            throw std::runtime_error(
                "Xios::read: field '" + fieldId + "' was expected to be read as a HField");
        }
        if (type != Type::DG) {
            throw std::runtime_error(
                "Xios::read: field '" + fieldId + "' was expected to be converted to a DGField");
        }

        // Create a HField to read into
        HField inputarray(Type::H);

        // Read into a temporary array without the halo
        ModelArray::DataType tempData;
        tempData.resize(halo.getInnerSize(), inputarray.nComponents());
        auto& dims = halo.getInnerShape();
        cxios_read_data_k82(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1]);

        // Set the inner block of the array based on what was read and exchange halos
        halo.setInnerBlock(tempData, inputarray.getDataRef());
        halo.exchangeHalos(inputarray.getDataRef());

        // Set the DGField based on the contents of the HField
        modelarray = 0;
        // FIXME: Conversion with overloaded '=' operator is known to be problematic
        modelarray = inputarray;
        return;
    }

    // Other field types should not need converting
    // NOTE: Here we assume that the U and V types are duplicates of H. This may not be the case in
    //       the future.
    if (type != expectedType
        && !(expectedType == Type::H && (type == Type::U || type == Type::V))) {
        throw std::runtime_error(
            "Xios::read: field '" + fieldId + "' does not have the expected type");
    }

    // Read into a temporary array without the halo
    ModelArray::DataType tempData;
    tempData.resize(halo.getInnerSize(), modelarray.nComponents());
    auto& dims = halo.getInnerShape();
    if (type == Type::H || type == Type::U || type == Type::V) {
        cxios_read_data_k82(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1]);
    } else if (type == Type::CG) {
        cxios_read_data_k82(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1]);
    } else if (type == Type::VERTEX) {
        cxios_read_data_k83(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1],
            ModelArray::size(ModelArray::Dimension::NCOORDS));
    } else if (type == Type::DG) {
        cxios_read_data_k83(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1],
            ModelArray::size(ModelArray::Dimension::DG));
    } else if (type == Type::DGSTRESS) {
        cxios_read_data_k83(fieldId.c_str(), fieldId.length(), tempData.data(), dims[0], dims[1],
            ModelArray::size(ModelArray::Dimension::DGSTRESS));
    } else {
        throw std::invalid_argument("Only HFields, UFields, VFields, VertexFields, DGFields, "
                                    "DGSFields, and CGFields are supported");
    }

    // Set the inner block of the array based on what was read and exchange halos
    halo.setInnerBlock(tempData, modelarray.getDataRef());
    halo.exchangeHalos(modelarray.getDataRef());
}

/*!
 * Dump the in-memory XIOS context definition as XML to an output stream.
 *
 *
 * @param os Output stream to write the XML to.
 */
void Xios::dumpXmlContext(std::ostream& os)
{
    if (!isEnabled) {
        Logged::warning("Xios::dumpXmlContext: XIOS is not enabled, skipping XML context dump");
        return;
    }

    xios::CContext* context = nullptr;
    cxios_context_get_current(&context);
    if (!context) {
        Logged::warning(
            "Xios::dumpXmlContext: Failed to retrive current context, skipping XML context dump");
        return;
    }

    os << "<?xml version=\"1.0\"?>\n"
       << "<simulation>\n"
       << context->toString() << "\n"
       << "</simulation>\n";
}

} // namespace Nextsim

#endif
