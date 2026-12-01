/*!
 * @author  Einar Olason <einar.olason@nersc.no>
 */

#include <ncDim.h>
#include <ncFile.h>
#include <ncVar.h>

#include "include/GeoreferencedInput.hpp"
#include "include/NetCDFUtils.hpp"
#include "include/constants.hpp"
#include "include/indexer.hpp"

namespace Nextsim {

void GeoreferencedInput::initialise(const TimePoint& time, const std::string& pathSpecIn,
    const std::string& ncLonNameIn, const std::string& ncLatNameIn, const std::string& ncTimeNameIn,
    const std::set<std::string>& forcingsIn,
    const std::set<std::pair<std::string, std::string>>& vectorsIn, const ModelArray& modelLonsIn,
    const ModelArray& modelLatsIn)
{
    currentTime = time;

    /* An artificial time range ending before the current time. Needed for
     * GeoreferencedInput::update
     */
    timeRange.before = time - Duration(2);
    timeRange.after = time - Duration(1);

    pathSpec = pathSpecIn;
    forcings = forcingsIn;
    vectors = vectorsIn;

    ncTimeName = ncTimeNameIn;
    ncLatName = ncLatNameIn;
    ncLonName = ncLonNameIn;

    modelLons = modelLonsIn;
    modelLats = modelLatsIn;

    /* Here we:
     *  - Read the dimensions in the netCDF file
     *  - Read the lon/lat coordinates
     *  - Calculate the weights
     *  - Calculate a reduced domain
     *  - Re-read the lon/lat coordinates
     * Now, everything should just work on the reduced coordinates. This reduces memory usage, and
     * is also good for MPI.
     */
    readDims();
    forcingLonLats = readRawData<double>(currentTime, { ncLatName, ncLonName });
    setWeights();
    tightenGrid();
    forcingLonLats = readRawData<double>(currentTime, { ncLatName, ncLonName });

    // Different methods for Mercator maps and curvilinear grids
    VectorRotator::Orientation orient;
    if (lonLat1D)
        orient = VectorRotator::Orientation::EAST_NORTH;
    else
        orient = VectorRotator::Orientation::GRID;

    rotator = std::make_unique<VectorRotator>(
        gridDims, forcingLonLats.at(ncLonName), forcingLonLats.at(ncLatName), orient);
}

void GeoreferencedInput::tightenGrid()
{
    // OpenMP can't deal with vectors in the reduction clause
    size_t gridStart0 = std::numeric_limits<size_t>::max();
    size_t gridStart1 = std::numeric_limits<size_t>::max();
    size_t gridEnd0 = 0;
    size_t gridEnd1 = 0;

    // Loop over all the points in the corner lists to find the grid boundaries
    for (const auto* cornerPtr : { &ij00, &ij01, &ij10, &ij11 }) {
#pragma omp parallel for default(none) shared(cornerPtr) reduction(min : gridStart0, gridStart1)   \
    reduction(max : gridEnd0, gridEnd1)
        for (const auto& point : *cornerPtr) {
            const auto ij = deIndexer(gridDims, point);

            // And apparently we shouldn't use std::min and std::max together with omp reduction
            if (ij[0] < gridStart0)
                gridStart0 = ij[0];
            if (ij[1] < gridStart1)
                gridStart1 = ij[1];
            if (ij[0] > gridEnd0)
                gridEnd0 = ij[0];
            if (ij[1] > gridEnd1)
                gridEnd1 = ij[1];
        }
    }

    // Update grid dimensions, now that we have start and end values
    // Careful with one-off!
    const std::vector<size_t> oldDims = gridDims;
    gridStart = { gridStart0, gridStart1 };
    gridDims[0] = gridEnd0 - gridStart[0] + 1;
    gridDims[1] = gridEnd1 - gridStart[1] + 1;

    // Loop again over the corner lists to shift the coordinates
    for (auto* cornerPtr : { &ij00, &ij01, &ij10, &ij11 }) {
#pragma omp parallel for
        for (auto& point : *cornerPtr) {
            const auto ij = deIndexer(oldDims, point);
            point = indexer(gridDims, { ij[0] - gridStart[0], ij[1] - gridStart[1] });
        }
    }
}

void GeoreferencedInput::readDims()
{
    // Get the grid dimensions from the frist variable in forcings
    const std::string& varName = *forcings.begin();
    const std::string fileName = formatFileName(currentTime, varName);
    try {
        const netCDF::NcFile ncFile(fileName, netCDF::NcFile::read);

        const std::vector<netCDF::NcDim> dims = ncFile.getVar(varName).getDims();
        const std::string timeDimName = ncFile.getVar(ncTimeName).getDims()[0].getName();
        for (const auto& dim : dims) {
            if (dim.getName() != timeDimName)
                gridDims.push_back(dim.getSize());
        }

        // Needs to be reversed because of netCDF shenanigans
        std::reverse(gridDims.begin(), gridDims.end());
        gridStart.assign(gridDims.size(), 0);

        // Read the dimensions of lat and long variables
        const std::vector<netCDF::NcDim> lonDims = ncFile.getVar(ncLonName).getDims();
        const std::vector<netCDF::NcDim> latDims = ncFile.getVar(ncLatName).getDims();

        if (latDims.size() == 1 && lonDims.size() == 1) {
            lonLat1D = true;
            if (lonDims[0].getSize() != gridDims[0] || latDims[0].getSize() != gridDims[1]) {
                throw std::runtime_error(
                    "GeoreferencedInput::readDims: Inconsistent dimension sizes for " + varName
                    + " and longitude and latitude variables: [" + std::to_string(gridDims[0]) + ","
                    + std::to_string(gridDims[1]) + "] and [" + std::to_string(lonDims[0].getSize())
                    + "," + std::to_string(latDims[0].getSize()) + "] respectively.\n");
            }
        } else if (latDims.size() == 2 && lonDims.size() == 2) {
            lonLat1D = false;
            if (latDims[1].getSize() != gridDims[0] || latDims[0].getSize() != gridDims[1]) {
                throw std::runtime_error(
                    "GeoreferencedInput::readDims: Inconsistent dimension sizes for " + varName
                    + " and longitude and latitude variables: [" + std::to_string(gridDims[0]) + ","
                    + std::to_string(gridDims[1]) + "] and [" + std::to_string(latDims[0].getSize())
                    + "," + std::to_string(latDims[1].getSize()) + "] respectively.\n");
            }
            if (lonDims[1].getSize() != gridDims[0] || lonDims[0].getSize() != gridDims[1]) {
                throw std::runtime_error(
                    "GeoreferencedInput::readDims: Inconsistent dimension sizes for " + varName
                    + " and longitude and latitude variables: [" + std::to_string(gridDims[0]) + ","
                    + std::to_string(gridDims[1]) + "] and [" + std::to_string(lonDims[0].getSize())
                    + "," + std::to_string(lonDims[1].getSize()) + "] respectively.\n");
            }
        } else {
            throw std::runtime_error(
                "GeoreferencedInput::readDims: Inconsistent dimension size for " + ncLonName
                + " and " + ncLatName + " " + std::to_string(lonDims.size()) + " and "
                + std::to_string(latDims.size()) + " respectively.\n");
        }
    } catch (const netCDF::exceptions::NcException& nce) {
        std::string ncWhat(nce.what());
        ncWhat += ": " + fileName;
        throw std::runtime_error("GeoreferencedInput::readDims:: " + ncWhat + "\n");
    }
}

void GeoreferencedInput::update(const TimePoint& time)
{
    currentTime = time;

    /* Only actually do something if we find ourselves outside the previous time range. We only
     * check timeRange.after, because time moves forward.
     */
    if (time > timeRange.after) {
        RawDataMap<FloatType> rawDataBefore, rawDataAfter;
        readRawForcing(rawDataBefore, rawDataAfter);

        rotateInputVectors(rawDataBefore);
        rotateInputVectors(rawDataAfter);

        forcingStateBefore = interpolateSpatially(rawDataBefore);
        forcingStateAfter = interpolateSpatially(rawDataAfter);
    }
}

void GeoreferencedInput::getField(const std::string& fieldName, ModelArrayAuto& destination) const
{
    // Just a linear interpolation between forcing data time steps.
    const auto frac = static_cast<FloatType>((currentTime - timeRange.before).seconds()
        / (timeRange.after - timeRange.before).seconds());

    const auto& before = forcingStateBefore.at(fieldName);
    const auto& after = forcingStateAfter.at(fieldName);

#if USE_KOKKOS
    const auto destinationDevice = destination.deviceView();
    overElementsAuto(OVER_ELEMENTS_LAMBDA(const ElementIndex i) {
        destinationDevice(i, 0) = frac * after(i, 0) + (1. - frac) * before(i, 0);
    });
#else
    destination.reinitialize();
    overElementsAuto(OVER_ELEMENTS_LAMBDA(
        const ElementIndex i) { destination[i] = frac * after[i] + (1 - frac) * before[i]; });
#endif
}

void GeoreferencedInput::setWeights()
{
    // Initialise the size of the weights and indexes
    xi.resize(modelLons.size());
    eta.resize(modelLons.size());

    ij00.resize(modelLons.size());
    ij01.resize(modelLons.size());
    ij10.resize(modelLons.size());
    ij11.resize(modelLons.size());

    // Different methods for Mercator maps and curvilinear grids
    if (lonLat1D)
        setWeights1D();
    else
        setWeights2D();
}

void GeoreferencedInput::setWeights1D()
{
    // Useful alias
    auto& forcingLons = forcingLonLats.at(ncLonName);

    // The latitude axis may be flipped, so it can't be a reference.
    auto forcingLats = forcingLonLats.at(ncLatName);

    bool flippedLats = false;
    if (forcingLats.front() > forcingLats.back()) {
        flippedLats = true;
        std::reverse(forcingLats.begin(), forcingLats.end());
    }

    // Careful to wrap the longitudes of the model the same as that of the data
    const double lon0 = *std::min_element(forcingLons.begin(), forcingLons.end());

#pragma omp parallel for
    for (size_t i = 0; i < modelLons.size(); ++i) {
        /* Calculate the weights on a local tangent plane, with
         * x = R \cos(\phi) \lambda
         * y = R \phi
         * but R and \cos(\phi) cancel out */

        // This is the target. It can be FloatType, because we don't use any trigometric functions
        const double x = wrapLon(modelLons[i], lon0);
        const double y = modelLats[i];

        // Find the bounding box
        size_t bLon
            = std::upper_bound(forcingLons.begin(), forcingLons.end(), x) - forcingLons.begin();
        size_t bLat
            = std::upper_bound(forcingLats.begin(), forcingLats.end(), y) - forcingLats.begin();

        // Just a quick check on latitude.
        // TODO: Check also longitude, taking periodicity into account.
        if (bLat == forcingLats.size())
            throw std::out_of_range("GeoreferencedInput::setWeights1D: Couldn't find "
                + std::to_string(x) + ", " + std::to_string(y) + " in the forcing grid.\n");

        size_t aLon = bLon - 1;
        size_t aLat = bLat - 1;

        /* Use modulo for periodic boundaries in longitude. Different formulations because aLon
         * maybe negative, but bLon is always positive.
         */
        aLon = (aLon % forcingLons.size() + forcingLons.size()) % forcingLons.size();
        bLon %= forcingLons.size();

        // Now for the weights
        const double x1 = forcingLons[aLon];
        const double x2 = forcingLons[bLon];
        const double y1 = forcingLats[aLat];
        const double y2 = forcingLats[bLat];

        xi[i] = wrapLon(x - x1, lon0) / wrapLon(x2 - x1, lon0);
        eta[i] = (y - y1) / (y2 - y1);

        // If we flipped the axis, we need to point to the right elements in the original vector
        if (flippedLats) {
            aLat = (forcingLats.size() - 1) - aLat;
            bLat = (forcingLats.size() - 1) - bLat;
        }

        // Record the bounds
        ij00[i] = indexer(gridDims, { aLon, aLat });
        ij10[i] = indexer(gridDims, { bLon, aLat });
        ij01[i] = indexer(gridDims, { aLon, bLat });
        ij11[i] = indexer(gridDims, { bLon, bLat });
    }
}

void GeoreferencedInput::setWeights2D()
{
    /* Call recursiveBisectSearch for the first point in each row of the model grid, starting off
     * with the full grid. The recursive routine returns false if it didn't find anything at the
     * given level, so a false here means the model point is not in the forcing data set grid.
     *
     * This recursiveBisectSearch call then gives us a starting point for findCellByWalking, which
     * uses cross multiplication to walk from an initial grid cell to a chosen neighbour. It is much
     * faster, but assumes that the grid is uniform and well behaved. This assumption is only true
     * locally - hence the initial search with recursiveBisectSearch.
     */
#pragma omp parallel for
    for (size_t j = 0; j < modelLons.dimensions()[1]; ++j) {
        if (const size_t k = indexer(modelLons.dimensions(), { 0, j }); !recursiveBisectSearch(
                k, modelLons[k], modelLats[k], 0, gridDims[0] - 1, 0, gridDims[1] - 1))
            throw std::out_of_range("GeoreferencedInput::setWeights2D: Couldn't find "
                + std::to_string(modelLons[k]) + ", " + std::to_string(modelLats[k])
                + " in the forcing grid.\n");

        for (size_t i = 1; i < modelLons.dimensions()[0]; ++i) {
            // Find cell by walking through the source grid - starting from the previous cell.
            const size_t k = indexer(modelLons.dimensions(), { i, j });
            ij00[k] = ij00[k - 1];
            ij01[k] = ij01[k - 1];
            ij10[k] = ij10[k - 1];
            ij11[k] = ij11[k - 1];
            findCellByWalking(modelLons[k], modelLats[k], k);
        }
    }
}

void GeoreferencedInput::findCellByWalking(
    const FloatType targetLon, const FloatType targetLat, const size_t k)
{
    // Useful aliases
    const auto& forcingLons = forcingLonLats.at(ncLonName);
    const auto& forcingLats = forcingLonLats.at(ncLatName);

    // A while(true) should work, but better safe than sorry!
    const size_t maxSteps = gridDims[0] * gridDims[1];
    for (size_t step = 0; step < maxSteps; ++step) {
        /* Cell corners, counter-clockwise:
         *
         *       p01 -------- p11
         *        |            |
         *        |            |
         *       p00 -------- p10
         */

        /* Project the corner points onto an orthographic projection, centred on the target. We do
         * the rest of the work in {x,y} coordinates. The target {x,y} is now always at the origin.
         */
        double x00, y00, x10, y10, x01, y01, x11, y11;
        orthographicProjection(
            forcingLons[ij00[k]], forcingLats[ij00[k]], targetLon, targetLat, x00, y00);
        orthographicProjection(
            forcingLons[ij10[k]], forcingLats[ij10[k]], targetLon, targetLat, x10, y10);
        orthographicProjection(
            forcingLons[ij01[k]], forcingLats[ij01[k]], targetLon, targetLat, x01, y01);
        orthographicProjection(
            forcingLons[ij11[k]], forcingLats[ij11[k]], targetLon, targetLat, x11, y11);

        /* Rotate the coordinates, so that the projected plane aligns with the source grid (at least
         * locally). */

        // Coordinates-of-element matrix in a 00-10-01-11 order as in ParametricMesh
        const Eigen::Matrix<double, 2, 4> coe({ { x00, x10, x01, x11 }, { y00, y10, y01, y11 } });

        // Connect the edge-midpoints to get the unit-vectors
        const Eigen::Matrix<double, 4, 1> ix({ -0.5, 0.5, -0.5, 0.5 });
        const Eigen::Matrix<double, 4, 1> iy({ -0.5, -0.5, 0.5, 0.5 });

        // Calculate unit vectors
        const Eigen::Matrix<double, 2, 1> ex = (coe * ix).normalized();
        const Eigen::Matrix<double, 2, 1> ey = (coe * iy).normalized();

        // Rotate the coordinates
        auto rot = [ex, ey](double& x, double& y) -> void {
            const Eigen::Matrix<double, 2, 1> coordVec = ex * x + ey * y;
            x = coordVec(0);
            y = coordVec(1);
        };
        rot(x00, y00);
        rot(x10, y10);
        rot(x01, y01);
        rot(x11, y11);

        // Test the four edges.
        auto cross = [](const double x0, const double y0, const double x1,
                         const double y1) -> double { return x0 * y1 - y0 * x1; };

        const std::array<double, 4> c = {
            cross(x10 - x00, y10 - y00, -x00, -y00), // bottom
            cross(x11 - x10, y11 - y10, -x10, -y10), // right
            cross(x01 - x11, y01 - y11, -x11, -y11), // top
            cross(x00 - x01, y00 - y01, -x01, -y01) // left
        };

        const auto it = std::min_element(c.begin(), c.end());
        const auto worstEdge = it - c.begin();

        /* If the smallest cross product is positive, the point is inside the cell. However, with
         * finite machine precision, findLocalCoordinates may not agree. If that's the case, we
         * should continue searching.
         */
        if (*it >= -10. * std::numeric_limits<double>::epsilon())
            if (findLocalCoordinates(k, x00, y00, x10, y10, x01, y01, x11, y11))
                return;

        // A lambda to shift the index by dij and check for bounds violation.
        auto shift = [targetLon, targetLat](const std::vector<size_t>& dims, const size_t loc,
                         const std::vector<int>& dij) -> size_t {
            std::vector<size_t> ij = deIndexer(dims, loc);
            ij[0] += dij[0];
            ij[1] += dij[1];

            if (ij[0] >= dims[0] || ij[1] >= dims[1]) {
                throw std::out_of_range("GeoreferencedInput::findCellByWalking: Point "
                    + std::to_string(targetLon) + ", " + std::to_string(targetLat)
                    + " is outside the grid.\n");
            }

            return indexer(dims, ij);
        };

        switch (worstEdge) {
        case 0: // bottom --j;
        {
            const std::vector dij = { 0, -1 };
            ij00[k] = shift(gridDims, ij00[k], dij);
            ij01[k] = shift(gridDims, ij01[k], dij);
            ij10[k] = shift(gridDims, ij10[k], dij);
            ij11[k] = shift(gridDims, ij11[k], dij);
            break;
        }
        case 1: // right ++i;
        {
            const std::vector dij = { 1, 0 };
            ij00[k] = shift(gridDims, ij00[k], dij);
            ij01[k] = shift(gridDims, ij01[k], dij);
            ij10[k] = shift(gridDims, ij10[k], dij);
            ij11[k] = shift(gridDims, ij11[k], dij);
            break;
        }
        case 2: // top ++j;
        {
            const std::vector dij = { 0, 1 };
            ij00[k] = shift(gridDims, ij00[k], dij);
            ij01[k] = shift(gridDims, ij01[k], dij);
            ij10[k] = shift(gridDims, ij10[k], dij);
            ij11[k] = shift(gridDims, ij11[k], dij);
            break;
        }
        case 3: // left --i;
        {
            const std::vector dij = { -1, 0 };
            ij00[k] = shift(gridDims, ij00[k], dij);
            ij01[k] = shift(gridDims, ij01[k], dij);
            ij10[k] = shift(gridDims, ij10[k], dij);
            ij11[k] = shift(gridDims, ij11[k], dij);
            break;
        }
        default:
            throw std::logic_error(
                "GeoreferencedInput::findCellByWalking: Invalid worst_edge value "
                + std::to_string(worstEdge) + ".\n");
        }
    }

    throw std::runtime_error("GeoreferencedInput::findCellByWalking: Failed to find the cell after "
        + std::to_string(maxSteps) + " steps.");
}

bool GeoreferencedInput::recursiveBisectSearch(const size_t k, const FloatType targetLon,
    const FloatType targetLat, const size_t i, const size_t ii, const size_t j, const size_t jj)
{
    // If one of the dimensions has collapsed, then the point is not here(!)
    if (i == ii || j == jj)
        return false;

    // Useful aliases
    const auto& forcingLons = forcingLonLats.at(ncLonName);
    const auto& forcingLats = forcingLonLats.at(ncLatName);

    /* Project the corner points onto an orthographic projection, centred on the target. We do the
     * rest of the work in {x,y} coordinates. The target {x,y} is now always at the origin.
     */
    double x00, y00, x10, y10, x01, y01, x11, y11;
    orthographicProjection(forcingLons[indexer(gridDims, { i, j })],
        forcingLats[indexer(gridDims, { i, j })], targetLon, targetLat, x00, y00);
    orthographicProjection(forcingLons[indexer(gridDims, { ii, j })],
        forcingLats[indexer(gridDims, { ii, j })], targetLon, targetLat, x10, y10);
    orthographicProjection(forcingLons[indexer(gridDims, { i, jj })],
        forcingLats[indexer(gridDims, { i, jj })], targetLon, targetLat, x01, y01);
    orthographicProjection(forcingLons[indexer(gridDims, { ii, jj })],
        forcingLats[indexer(gridDims, { ii, jj })], targetLon, targetLat, x11, y11);

    // If we're not inside the bounding box, then there's no point in going further
    if (!pointInBoundingBox({ x00, x10, x01, x11 }, { y00, y10, y01, y11 }))
        return false;

    // If the size of the box is one, then we can try to find the local coordinates
    if (ii == i + 1 && jj == j + 1) {
        // Save the index
        ij00[k] = indexer(gridDims, { i, j });
        ij10[k] = indexer(gridDims, { ii, j });
        ij01[k] = indexer(gridDims, { i, jj });
        ij11[k] = indexer(gridDims, { ii, jj });

        // Try to find local coordinates
        return findLocalCoordinates(k, x00, y00, x10, y10, x01, y01, x11, y11);
    }

    // Bisect and call self to continue searching
    const size_t iHalf = (i + ii) / 2;
    const size_t jHalf = (j + jj) / 2;

    // Search quadrant 00
    if (recursiveBisectSearch(k, targetLon, targetLat, i, iHalf, j, jHalf))
        return true;

    // Search quadrant 10
    if (recursiveBisectSearch(k, targetLon, targetLat, iHalf, ii, j, jHalf))
        return true;

    // Search quadrant 01
    if (recursiveBisectSearch(k, targetLon, targetLat, i, iHalf, jHalf, jj))
        return true;

    // Search quadrant 11
    if (recursiveBisectSearch(k, targetLon, targetLat, iHalf, ii, jHalf, jj))
        return true;

    // Nothing found
    return false;
}

void GeoreferencedInput::orthographicProjection(const double lon, const double lat,
    const FloatType lon0, const FloatType lat0, double& x, double& y)
{
    /* Most of these are used twice, but not all. But anyway, it's easier to read like this, and the
     * compiler should optimise the excessive assignments out, right?
     */
    auto rad = [](const double deg) -> double { return deg * M_PI / 180.0; };

    const double cosPhi = std::cos(rad(lat));
    const double cosPhi0 = std::cos(rad(lat0));
    const double sinPhi = std::sin(rad(lat));
    const double sinPhi0 = std::sin(rad(lat0));
    const double cosDeltaLambda = std::cos(rad(lon - lon0));
    const double sinDeltaLambda = std::sin(rad(lon - lon0));

    // Projected coordinates
    x = cosPhi * sinDeltaLambda;
    y = cosPhi0 * sinPhi - sinPhi0 * cosPhi * cosDeltaLambda;

    // If the point is outside the projected area, then we move it to the map edge
    if (const double c = sinPhi0 * sinPhi - cosPhi0 * cosPhi * cosDeltaLambda; std::cos(c) < 0.) {
        x = std::copysign(1., x);
        y = std::copysign(1., y);
    }
}

bool GeoreferencedInput::pointInBoundingBox(
    const std::vector<double>& xCorners, const std::vector<double>& yCorners)
{
    const double xMin = *std::min_element(xCorners.begin(), xCorners.end());
    const double xMax = *std::max_element(xCorners.begin(), xCorners.end());

    const double yMin = *std::min_element(yCorners.begin(), yCorners.end());
    const double yMax = *std::max_element(yCorners.begin(), yCorners.end());

    // The target point is at the origin
    return 0. >= xMin && 0. <= xMax && 0. >= yMin && 0. <= yMax;
}

bool GeoreferencedInput::findLocalCoordinates(const size_t k, const double x00, const double y00,
    const double x10, const double y10, const double x01, const double y01, const double x11,
    const double y11)
{
    /*
     * Cell corners:
     *
     *       p01 -------- p11
     *        |            |
     *        |            |
     *       p00 -------- p10
     *
     * Local coordinates:
     *
     *       eta = 1
     *          ^
     *          |
     *          |
     *       eta = 0
     *
     *       xi = 0 ---> xi = 1
     */

    // Initial guess.
    // The centre of the cell is usually a reasonable starting point.
    xi[k] = 0.5;
    eta[k] = 0.5;

    /* Newton iteration:
     *     F(xi, eta) = mapping(xi, eta) - query_point
     */
    for (int iteration = 0; iteration < 20; ++iteration) {
        // What is the right tolerance for both single and double? I guess this is fine.
        constexpr double tolerance = 10 * std::numeric_limits<double>::epsilon();

        // Bilinear mapping from local coordinates to physical coordinates.
        const double N00 = (1 - xi[k]) * (1 - eta[k]);
        const double N10 = xi[k] * (1 - eta[k]);
        const double N01 = (1 - xi[k]) * eta[k];
        const double N11 = xi[k] * eta[k];

        const double xp = N00 * x00 + N10 * x10 + N01 * x01 + N11 * x11;
        const double yp = N00 * y00 + N10 * y10 + N01 * y01 + N11 * y11;

        // Convergence test - target is at origin
        if (std::sqrt(xp * xp + yp * yp) < tolerance)
            break;

        /* Jacobian:
         *     [ dx/dxi   dx/deta ]
         * J = [                  ]
         *     [ dy/dxi   dy/deta ]
         */
        const double dx_dxi = (1 - eta[k]) * (x10 - x00) + eta[k] * (x11 - x01);
        const double dx_deta = (1 - xi[k]) * (x01 - x00) + xi[k] * (x11 - x10);
        const double dy_dxi = (1 - eta[k]) * (y10 - y00) + eta[k] * (y11 - y01);
        const double dy_deta = (1 - xi[k]) * (y01 - y00) + xi[k] * (y11 - y10);

        const double determinant = dx_dxi * dy_deta - dx_deta * dy_dxi;

        // Check if the cell is degenerate
        if (std::abs(determinant) < tolerance)
            return false;

        /* Solve:
         *     J [d_xi ] = -F
         *       [d_eta]
         */
        xi[k] -= (xp * dy_deta - dx_deta * yp) / determinant;
        eta[k] += (dy_dxi * xp - dx_dxi * yp) / determinant;

        // If the solution is far outside the cell, then this is probably not the correct cell.
        if (xi[k] < -0.1 || xi[k] > 1.1 || eta[k] < -0.1 || eta[k] > 1.1)
            return false;
    }

    // Check whether the point is actually inside the cell.
    if (!(xi[k] >= 0. && xi[k] <= 1. && eta[k] >= 0. && eta[k] <= 1.))
        return false;

    return true;
}

#if USE_KOKKOS
namespace {

    template <typename DataView, typename IndexView, typename WeightView>
    void interpolateSpatiallyOnDevice(const DataView& data, const IndexView& ij00,
        const IndexView& ij10, const IndexView& ij01, const IndexView& ij11, const WeightView& xi,
        const WeightView& eta, const DeviceViewMA& result)
    {
        ModelComponent::overElementsAuto(OVER_ELEMENTS_LAMBDA(const ElementIndex i) {
            const FloatType f00 = data(ij00[i]);
            const FloatType f10 = data(ij10[i]);
            const FloatType f01 = data(ij01[i]);
            const FloatType f11 = data(ij11[i]);

            const auto xii = static_cast<FloatType>(xi(i));
            const auto etai = static_cast<FloatType>(eta(i));

            const FloatType N00 = (1 - xii) * (1 - etai);
            const FloatType N10 = xii * (1 - etai);
            const FloatType N01 = (1 - xii) * etai;
            const FloatType N11 = xii * etai;

            result(i, 0) = N00 * f00 + N10 * f10 + N01 * f01 + N11 * f11;
        });
    }

}
#endif

GeoreferencedInput::ForcingDataMap GeoreferencedInput::interpolateSpatially(
    const RawDataMap<FloatType>& rawData) const
{
    ForcingDataMap state;

#if USE_KOKKOS
    const auto ij00Device = makeKokkosDeviceViewMap<MakeViewOptions::ALWAYS_COPY>("ij00", ij00);
    const auto ij10Device = makeKokkosDeviceViewMap<MakeViewOptions::ALWAYS_COPY>("ij10", ij10);
    const auto ij01Device = makeKokkosDeviceViewMap<MakeViewOptions::ALWAYS_COPY>("ij01", ij01);
    const auto ij11Device = makeKokkosDeviceViewMap<MakeViewOptions::ALWAYS_COPY>("ij11", ij11);
    const auto xiDevice = makeKokkosDeviceViewMap<MakeViewOptions::ALWAYS_COPY>("xi", xi);
    const auto etaDevice = makeKokkosDeviceViewMap<MakeViewOptions::ALWAYS_COPY>("eta", eta);
#endif

    for (const auto& dataPair : rawData) {
        // Structured bindings and omp don't mesh
        const std::string& name = dataPair.first;
        const std::vector<FloatType>& data = dataPair.second;

        ModelArray ma;
        ma.reinitialize();
#if USE_KOKKOS
        const auto dataDevice = makeKokkosDeviceViewMap<MakeViewOptions::ALWAYS_COPY>("data", data);
        DeviceViewMA maDevice(Kokkos::ViewAllocateWithoutInitializing("interpolated field"),
            ma.getDataRef().rows(), ma.getDataRef().cols());
        interpolateSpatiallyOnDevice(dataDevice, ij00Device, ij10Device, ij01Device, ij11Device,
            xiDevice, etaDevice, maDevice);
        state.emplace(name, std::move(maDevice));
#else
        overElementsAuto(OVER_ELEMENTS_LAMBDA(const ElementIndex i) {
            const FloatType f00 = data[ij00[i]];
            const FloatType f10 = data[ij10[i]];
            const FloatType f01 = data[ij01[i]];
            const FloatType f11 = data[ij11[i]];

            const auto xii = static_cast<FloatType>(xi[i]);
            const auto etai = static_cast<FloatType>(eta[i]);

            const FloatType N00 = (1 - xii) * (1 - etai);
            const FloatType N10 = xii * (1 - etai);
            const FloatType N01 = (1 - xii) * etai;
            const FloatType N11 = xii * etai;

            ma[i] = N00 * f00 + N10 * f10 + N01 * f01 + N11 * f11;
        });
        state.emplace(name, std::move(ma));
#endif
    }

    return state;
}

void GeoreferencedInput::rotateInputVectors(RawDataMap<FloatType>& rawData)
{
    // Useful alias
    const auto& forcingLats = forcingLonLats.at(ncLatName);

    for (const auto& [uName, vName] : vectors) {
        auto& uData = rawData.at(uName);
        auto& vData = rawData.at(vName);

        rotator->fromParametricMesh(uData, vData);

        /* We may have a lat/lon dataset with vector data at the pole (ERA5)!
         * Now that we've rotated the vectors, the proper value at the pole can reasonably be
         * interpolated as the mean of all surrounding values.
         * The longitude limit of 89.9 degrees corresponds to sin(89.9) = 0.999998 (five nines), so
         * if we get closer to the pole thant his, then we'll have problems with the vector rotator
         * (assuming double precision).
         */
        if (lonLat1D && *std::max_element(forcingLats.begin(), forcingLats.end()) >= 89.9) {
            rotator->fixLonLatPole(uData, vData, forcingLats);
        }
    }
}

std::vector<TimePoint> GeoreferencedInput::getTimeFromNetCDF(const netCDF::NcFile& ncFile) const
{
    // Read the time axis
    const netCDF::NcDim timeDim = ncFile.getDim(ncTimeName);
    // Read the time variable
    const netCDF::NcVar timeVar = ncFile.getVar(ncTimeName);
    // Get the time axis as a vector. We use double here, because Duration expects double.
    std::vector<double> timeVec(timeDim.getSize());
    timeVar.getVar(timeVec.data());

    // Time units nonsense
    std::string unitStr, timeUnit, sinceKeyWord, timeOrigin;
    timeVar.getAtt("units").getValues(unitStr);
    std::stringstream ss(unitStr);
    ss >> timeUnit >> sinceKeyWord >> timeOrigin;

    // Get a TimePoint for the origin
    const TimePoint timePointOrigin = TimePoint(timeOrigin);

    // Multiply the time axis to get seconds
    double multiplier;
    if (timeUnit == "seconds")
        multiplier = 1.;
    else if (timeUnit == "minutes")
        multiplier = 60.;
    else if (timeUnit == "hour" || timeUnit == "hours")
        multiplier = 3600.;
    else if (timeUnit == "days")
        multiplier = 24. * 3600.;
    else
        throw std::runtime_error("GeoreferencedInput::readRawForcing(): unsupported time unit "
            + timeUnit + " in '" + unitStr + "'.\n");

    // Create and return a vector of TimePoints
    std::vector<TimePoint> timePointVec(timeVec.size());
    for (size_t i = 0; i < timeVec.size(); ++i)
        timePointVec[i] = timePointOrigin + Duration(timeVec[i] * multiplier);

    return timePointVec;
}

void GeoreferencedInput::readRawForcing(
    RawDataMap<FloatType>& rawDataBefore, RawDataMap<FloatType>& rawDataAfter)
{
    /* First we find the correct time, time slice, and files. For multi-file datasets we just pick
     * any (first) file/variable.
     */
    std::string fileName = formatFileName(currentTime, *forcings.begin());
    size_t targetTIndexAfter, targetTIndexBefore;
    try {
        const netCDF::NcFile ncFile(fileName, netCDF::NcFile::read);
        const std::vector<TimePoint> timeVec = getTimeFromNetCDF(ncFile);

        // Get the index of the first TimePoint greater than the target.
        targetTIndexAfter = std::find_if(timeVec.begin(), timeVec.end(),
                                // currentTime can't be captured directly in the lambda function
                                [t0 = currentTime](const TimePoint t) { return t > t0; })
            - timeVec.begin();

        targetTIndexBefore = targetTIndexAfter - 1;
        timeRange.before = timeVec[targetTIndexBefore];
        timeRange.after = timeVec[targetTIndexAfter];

        // Lambda to check that the date exists in a file. Keep fileName for the try/catch
        auto checkDate = [&fileName, this](const size_t targetTIndex, const TimePoint& time) {
            fileName = formatFileName(time, *forcings.begin());
            const netCDF::NcFile ncFileToCheck(fileName, netCDF::NcFile::read);

            if (const std::vector<TimePoint> timeToCheck = getTimeFromNetCDF(ncFileToCheck);
                timeToCheck[targetTIndex] != time)
                throw std::runtime_error("GeoreferencedInput::readRawForcing: Time stamp "
                    + time.format() + " not found in " + fileName + ".\n");
        };

        /* We need to check if targetTIndexAfter is actually pointing at the right time, or if we
         * need to go on to the next file. Lucky for us, std::find_if returns timeVec.end() if it
         * finds nothing, so targetTIndexBefore is always right.
         */
        if (targetTIndexAfter == timeVec.size()) {
            // Assume time is increasing at a constant rate(!)
            timeRange.after = timeRange.before + Duration(timeVec[1] - timeVec[0]);
            targetTIndexAfter = 0;

            checkDate(targetTIndexAfter, timeRange.after);
        }

        /* Here we check if targetTIndexBefore is still pointing to the current file, or if we need
         * to go to the file before. The problem is that in order to set targetTIndexBefore
         * correctly, we need to know how long that file is, so we read in the new file to find the
         * last index.
         */
        if (targetTIndexAfter == 0) {
            // Assume time is increasing at a constant rate(!)
            timeRange.before = timeRange.after - Duration(timeVec[1] - timeVec[0]);

            // Read in the new file to find the last index. Keep fileName for the try/catch
            fileName = formatFileName(timeRange.before, *forcings.begin());
            netCDF::NcFile ncFileBefore(fileName, netCDF::NcFile::read);
            const netCDF::NcDim timeDimBefore = ncFileBefore.getDim(ncTimeName);
            // Better close the file here, because checkDate will want to open it.
            ncFileBefore.close();

            targetTIndexBefore = timeDimBefore.getSize() - 1;

            checkDate(targetTIndexBefore, timeRange.before);
        }

    } catch (const netCDF::exceptions::NcException& nce) {
        std::string ncWhat(nce.what());
        ncWhat += ": " + fileName;
        throw std::runtime_error("GeoreferencedInput::readRawForcing: " + ncWhat + "\n");
    }

    // Read the data
    rawDataBefore = readRawData<FloatType>(timeRange.before, forcings, targetTIndexBefore);
    rawDataAfter = readRawData<FloatType>(timeRange.after, forcings, targetTIndexAfter);
}

template <typename T>
GeoreferencedInput::RawDataMap<T> GeoreferencedInput::readRawData(
    const TimePoint& time, const std::set<std::string>& fields, const size_t timeIndex) const
{
    RawDataMap<T> data;
    std::string fileName;

    // Loop over the variable names at the top, because we may have one variable per file.
    for (const std::string& varName : fields) {
        try {

            // We may need to be more careful selecting the right file if we're reading lat/lon info
            if (varName == ncLonName || varName == ncLatName)
                fileName = formatFileName(time, *forcings.begin());
            else
                fileName = formatFileName(time, varName);

            netCDF::NcFile ncFile(fileName, netCDF::NcFile::read);

            // Don't try to read non-existent data
            if (ncFile.getVars().count(varName) == 0)
                continue;

            netCDF::NcVar var = ncFile.getVar(varName);
            std::vector<netCDF::NcDim> dims = var.getDims();

            /* Populate start and count, based on the already established gridStart and gridDims,
             * while taking the time dimension into account.
             * NB! j needs to run backwards because of netCDF shenanigans
             * NB! If we're reading lon/lat from a Mercator map we can assume lon is the first and
             * lat the second dimension.
             */
            std::vector<size_t> start, count;
            if (lonLat1D && varName == ncLonName) {
                start.push_back(gridStart[0]);
                count.push_back(gridDims[0]);
            } else if (lonLat1D && varName == ncLatName) {
                start.push_back(gridStart[1]);
                count.push_back(gridDims[1]);
            } else {
                size_t j = gridDims.size() - 1;
                for (const auto& dim : dims) {
                    if (dim.getName() == ncFile.getVar(ncTimeName).getDims()[0].getName()) {
                        start.push_back(timeIndex);
                        count.push_back(1);
                    } else {
                        start.push_back(gridStart[j]);
                        count.push_back(gridDims[j]);
                        --j;
                    }
                }
            }

            // Resize and read!
            data[varName] = std::vector<T>(std::accumulate(
                count.begin(), count.end(), static_cast<size_t>(1), std::multiplies<>()));
            readNetCDFVar(var, start, count, data.at(varName).data());

        } catch (const netCDF::exceptions::NcException& nce) {
            std::string ncWhat(nce.what());
            ncWhat += ": " + fileName;
            throw std::runtime_error("GeoreferencedInput::readRawData: " + ncWhat + "\n");
        }
    }
    return data;
}

}
