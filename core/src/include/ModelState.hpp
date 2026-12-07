/*!
 * @author  Tim Spain <timothy.spain@nersc.no>
 */

#ifndef MODELSTATE_HPP
#define MODELSTATE_HPP

#include "ModelArray.hpp"

#include "include/ConfigMap.hpp"
#include "include/ModelArrayAccessor.hpp"

#include <functional>
#include <map>
#include <string>
#include <utility>
#include <variant>

namespace Nextsim {

struct ModelState {
    typedef std::map<std::string, ModelArray> DataMap;
    //! Deferred accessor or reference to a read-only array.
    class DataReference {
    public:
        explicit DataReference(const ModelArray& array)
            : reference(std::cref(array))
        {
        }
        explicit DataReference(const ModelArrayAccessorBase<>& accessor)
            : reference(accessor)
        {
        }

        //! Resolves the reference; accessor-backed data may synchronize to the host.
        [[nodiscard]] const ModelArray& get() const
        {
            if (const auto* accessor = std::get_if<ModelArrayAccessorBase<>>(&reference)) {
                return accessor->getHostRO();
            }
            return std::get<std::reference_wrapper<const ModelArray>>(reference).get();
        }

    private:
        std::variant<ModelArrayAccessorBase<>, std::reference_wrapper<const ModelArray>> reference;
    };
    typedef std::map<std::string, DataReference> ReferenceMap;

    DataMap data;
    ConfigMap config;
    ReferenceMap references;

    /*!
     * @brief Adds a deferred reference to an existing array.
     *
     * The array is not copied. It must outlive this ModelState's use of the
     * reference. The reference is evaluated only when data is requested.
     *
     * @param name Name used to identify the array in this state.
     * @param array Array to reference.
     */
    void addReference(const std::string& name, const ModelArray& array)
    {
        references.emplace(name, array);
    }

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
     * @brief Iterates over owned data and deferred data references.
     *
     * Owned data takes precedence when a name exists in both maps. The
     * callback receives the name and a deferred reference; calling get() on
     * that reference resolves the array and may synchronize it to the host.
     *
     * @param fn Callable accepting (const std::string&, const DataReference&).
     */
    template <typename Fn> void forEachDataReference(Fn&& fn) const
    {
        for (const auto& [name, array] : data) {
            fn(name, DataReference(array));
        }
        for (const auto& [name, array] : references) {
            if (data.count(name) == 0) {
                fn(name, array);
            }
        }
    }

    /*!
     * @brief Iterates over all arrays, resolving deferred references.
     *
     * Owned data takes precedence when a name exists in both maps. Deferred
     * references are resolved immediately before their array is passed to the
     * callback.
     *
     * @param fn Callable accepting (const std::string&, const ModelArray&).
     */
    template <typename Fn> void forEachData(Fn&& fn) const
    {
        forEachDataReference(
            [&fn](const std::string& name, const DataReference& array) { fn(name, array.get()); });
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
                data.emplace(name, array.get());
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
