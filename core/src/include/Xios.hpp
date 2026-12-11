/*!
 * @author  Tom Meltzer <tdm39@cam.ac.uk>
 * @author  Joe Wallwork <jw2423@cam.ac.uk>
 * @author  Adeleke Bankole <ab3191@cam.ac.uk>
 * @brief   XIOS interface header
 * @details
 * Header file for XIOS interface
 */
#ifndef SRC_INCLUDE_XIOS_HPP
#define SRC_INCLUDE_XIOS_HPP

#include "date.hpp"
#if USE_XIOS

#include "include/Configured.hpp"
#include "include/Logged.hpp"
#include "include/ModelArray.hpp"
#include "include/Time.hpp"
#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/format.hpp>
#include <boost/format/group.hpp>
#include <include/xios_c_interface.hpp>
#include <mpi.h>

namespace Nextsim {

// Forward declarations to avoid circular dependencies
class ParaGridIO;

class Xios : public Configured<Xios> {
private:
    //! Private constructor
    Xios();

    //! Performs some one-time initialization for the class. Returns true.
    static bool doOnce();

public:
    ~Xios();

    //! Prevent copying
    Xios(const Xios&) = delete;

    //! Define Xios handler Singleton
    inline static Xios& getInstance()
    {
        static Xios instance = Xios();
        return instance;
    };

    /* Help config */
    static HelpMap& getHelpText(HelpMap& map, bool getAll);
    static HelpMap& getHelpRecursive(HelpMap& map, bool getAll);

    /* Initialization and finalization */
    void close_context_definition();
    void context_finalize();
    static void finalize();
    bool isInitialized();

    /* Configuration */
    void configure() override;
    static void setSphericalCoordinates(const bool isSpherical) { spherical = isSpherical; }
    static bool sphericalCoordinates() { return spherical; }

    /* Calendar, date and duration */
    void setCalendarStart(const TimePoint& start);
    void setCalendarStep(const int stepNumber);
    void incrementCalendar();
    TimePoint getCalendarStart();
    int getCalendarStep();
    TimePoint getCurrentDate();

    /* Axis */
    size_t getAxisSize(const std::string& axisId);

    /* Field */
    void setPrognosticFieldType(const std::string& fieldId, const ModelArray::Type& type);
    void setDiagnosticFieldType(const std::string& fieldId, const ModelArray::Type& type);

    enum {
        ENABLED_KEY,
        DIAGNOSTIC_PERIOD_KEY,
        DIAGNOSTIC_FILE_KEY,
        DIAGNOSTIC_FIELD_NAMES_KEY,
        ERA5_FORCING_FILE_KEY,
        TOPAZ_FORCING_FILE_KEY,
        CONFIG_DUMP_FILE_KEY,
    };

protected:
    bool isConfigured;

private:
    inline static bool isEnabled = false;
    MPI_Comm clientComm;
    MPI_Fint clientComm_F;
    MPI_Fint nullComm_F;
    int mpi_rank { 0 };
    int mpi_size { 0 };
    int cStrLen { 20 }; // Length of C-strings passed to XIOS

    /* Configuration */
    void parseConfig();
    inline static bool spherical = false;

    /* Client */
    const std::string clientId = "client";
    void setupClient();

    /* Context */
    enum {
        PRE_DEFINITION, // XIOS context has not yet been initialized
        DEFINITION_OPEN, // XIOS context has been initialized but the definition has not been closed
        DEFINITION_CLOSED, // XIOS context definition has been closed
    };
    int contextStatus = PRE_DEFINITION;
    const std::string contextId = "nextSIM-DG";
    void setupContext();

    /* Calendar, date and duration */
    xios::CCalendarWrapper* clientCalendar;
    std::string convertXiosDatetimeToString(
        const cxios_date& datetime, const bool isoFormat = true);
    cxios_date convertStringToXiosDatetime(std::string datetime, const bool isoFormat = true);
    std::string convertCStrToCppStr(const char* cStr, int cStrLen);
    Duration convertDurationFromXios(const cxios_duration& duration);
    cxios_duration convertDurationToXios(const Duration& duration);
    void setupCalendar();

    /* Axis */
    xios::CAxis* getAxis(const std::string& axisId);
    const std::string era5interpId = "era5interp";
    const std::string era5HGridHR = "HGridEra5HR";

    /* Domain */
    // NOTE: Dimension names get processed as <dim>_<domainId> by XIOS, so we define the domainIds
    //       so that these coincide with the altnames when applied to dimensions x and y.
    std::map<ModelArray::Type, std::string> domainIds = {
        // Standard cell-based x- and y-dimensions (alt. names x_dim and y_dim)
        { ModelArray::Type::H, "dim" },
        { ModelArray::Type::U, "dim" },
        { ModelArray::Type::V, "dim" },
        { ModelArray::Type::DG, "dim" },
        { ModelArray::Type::DGSTRESS, "dim" },
        // Vertex-based x- and y-dimensions (alt. names x_vertex and y_vertex)
        { ModelArray::Type::VERTEX, "vertex" },
        // CG-based x- and y-dimensions (alt. names x_cg and y_cg)
        { ModelArray::Type::CG, "cg" },
    };
    std::map<ModelArray::Type, std::string> EAR5domainIds = {
        { ModelArray::Type::H, "dim" },
    };
    std::map<std::string, bool> domainWritten = {
        { "dim", false },
        { "vertex", false },
        { "cg", false },
    };
    xios::CDomainGroup* getDomainGroup();
    xios::CDomain* getDomain(const std::string& domainId);
    void setupDomains();

    /* Grid */
    xios::CGrid* getGrid(const std::string& gridId);
    std::map<ModelArray::Type, std::string> gridIds = {
        { ModelArray::Type::H, "HGrid" },
        { ModelArray::Type::U, "UGrid" },
        { ModelArray::Type::V, "VGrid" },
        { ModelArray::Type::DG, "DGGrid" },
        { ModelArray::Type::DGSTRESS, "DGSGrid" },
        { ModelArray::Type::VERTEX, "VertexGrid" },
        { ModelArray::Type::CG, "CGGrid" },
    };
    std::map<ModelArray::Type, std::string> ERA5GridIds = {
        { ModelArray::Type::H, "HGridEra5HR" },
    };
    void setupGrids();

    /* Field */
    xios::CFieldGroup* getFieldGroup();
    xios::CField* getField(const std::string& fieldId);
    std::set<std::string> outputRestartFieldNames;
    std::set<std::string> inputRestartFieldNames;
    std::set<std::string> diagnosticFieldNames;
    std::set<std::string> era5ForcingFieldNames;
    std::set<std::string> topazForcingFieldNames;
    std::set<std::string> fieldNames;
    void createField(const std::string& fieldId, const std::string& fileId);
    std::string getFieldIOId(const std::string& fieldId, const int ioType);
    std::string createInputField(const std::string& fieldId, const int ioType);
    void setFieldOperation(const std::string& fieldId, const int ioType);
    void setFieldReadAccess(const std::string& fieldId, const bool& readAccess);
    void setFieldGridRef(const std::string& fieldId, const std::string& gridRef);
    void setFieldFreqOffset(const std::string& fieldId, const Duration& freqOffset);
    bool getFieldReadAccess(const std::string& fieldId);
    Duration getFieldFreqOffset(const std::string& fieldId);
    ModelArray::Type getFieldType(const std::string& fieldId);
    std::map<std::string, ModelArray::Type> fieldTypes;
    void setupFields();
    void setFieldType(const std::string& fieldId, const ModelArray::Type& type, const int ioType);
    std::set<std::string> inputFieldsToConvert;

    /* File */
    xios::CFileGroup* getFileGroup();
    xios::CFile* getFile(const std::string& fileId);
    int getFileIOType(const std::string& fileId);
    std::string outputFileId;
    std::string outputFormatStr = "%y-%mo-%dT%h:%mi:%sZ";
    std::string inputFileId;
    std::string diagnosticFilename;
    std::string diagnosticFileId;
    std::string diagnosticFormatStr = "%y-%mo-%dT%h:%mi:%sZ";
    std::string era5ForcingFilename;
    std::string era5ForcingFileId;
    std::string topazForcingFilename;
    std::string topazForcingFileId;
    enum {
        NOT_READ, // Either unused or generically written but not read
        OUTPUT_RESTART, // Written as restart
        INPUT_RESTART, // Read as restart
        DIAGNOSTIC, // Written as diagnostic
        ERA5_FORCING, // Read as ERA5 forcing
        TOPAZ_FORCING, // Read as TOPAZ forcing
    };
    const std::map<int, std::string&> fileMap = {
        { OUTPUT_RESTART, outputFileId },
        { INPUT_RESTART, inputFileId },
        { DIAGNOSTIC, diagnosticFileId },
        { ERA5_FORCING, era5ForcingFileId },
        { TOPAZ_FORCING, topazForcingFileId },
    };
    void setupFiles();
    void createFile(const std::string& fileId);
    void fileAddField(const std::string& fileId, const std::string& fieldId);
    std::vector<std::string> fileGetFieldIds(const std::string& fileId);
    const std::map<std::string, std::string> formatStrMap = {
        { "%Y", "%y" },
        { "%m-", "%mo-" },
        { "%H", "%h" },
        { "%M", "%mi" },
        { "%S", "%s" },
    };
    void postprocessOutputFiles();

    /* I/O */
    void read(const std::string& fieldId, ModelArray& modelarray);
    void write(const std::string& fieldId, const ModelArray& modelarray);
    void dumpXmlContext(std::ostream& os);

    /* Declare any classes that need to access private members */
    friend ParaGridIO;
};
}

#endif // USE_XIOS
#endif
