/*!
 * @author  Tim Spain <timothy.spain@nersc.no>
 */

#ifndef MODELSTATE_HPP
#define MODELSTATE_HPP

#include "ModelArray.hpp"

#include "include/ConfigMap.hpp"
#include "include/ModelArrayAccessor.hpp"

#include <map>
#include <string>
#include <utility>

namespace Nextsim {

struct ModelState {
    typedef std::map<std::string, ModelArray> DataMap;
    typedef std::map<std::string, ModelArrayAccessorBase<>> ReferenceMap;

    DataMap data;
    ConfigMap config;
    ReferenceMap references;

    /*!
     * @brief Adds a deferred reference through a model-array accessor.
     *
     * The accessor is copied into the reference map and not queried until the
     * reference is evaluated, avoiding an early host-device synchronization.
     * Its underlying ModelArrayStore field must remain valid while the
     * reference is in use.
     *
     * @param name Name used to identify the array in this state.
     * @param accessor Read-only accessor that supplies the array on demand.
     */
    void addReference(const std::string& name, const ModelArrayAccessorBase<>& accessor)
    {
        references.emplace(name, accessor);
    }

    /*!
     * @brief Iterates over owned data and deferred accessor references.
     *
     * Owned data takes precedence when a name exists in both maps. The
     * callback receives each array after accessor-backed references have been
     * resolved, which may synchronize device data to the host.
     *
     * @param fn Callable accepting (const std::string&, const ModelArray&).
     */
    template <typename Fn> void forEachData(Fn&& fn) const
    {
        for (const auto& [name, array] : data) {
            fn(name, array);
        }
        for (const auto& [name, array] : references) {
            if (data.count(name) == 0) {
                fn(name, array.getHostRO());
            }
        }
    }

    /*!
     * @brief Copies deferred arrays into owned data and removes the references.
     *
     * Existing owned data takes precedence for duplicate names. Every
     * remaining reference is evaluated, which may synchronize device data to
     * the host.
     */
    void materializeReferences()
    {
        for (const auto& [name, array] : references) {
            if (data.count(name) == 0) {
                data.emplace(name, array.getHostRO());
            }
        }
        references.clear();
    }

    inline ModelState& merge(ModelState& source)
    {
        data.merge(source.data);
        references.merge(source.references);
        config.merge(source.config);
        return *this;
    }

    inline ModelState& merge(ModelState&& source)
    {
        data.merge(std::move(source.data));
        references.merge(std::move(source.references));
        config.merge(std::move(source.config));
        return *this;
    }

    inline ModelState& merge(ConfigMap& configSrc)
    {
        config.merge(configSrc);
        return *this;
    }

    inline ModelState& merge(ConfigMap&& configSrc)
    {
        config.merge(std::move(configSrc));
        return *this;
    }

    inline ModelState& merge(DataMap& dataSrc)
    {
        data.merge(dataSrc);
        return *this;
    }

    inline ModelState& merge(DataMap&& dataSrc)
    {
        data.merge(std::move(dataSrc));
        return *this;
    }
};

} /* namespace Nextsim */

#endif /* MODELSTATE_HPP */
