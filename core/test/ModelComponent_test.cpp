/*!
 * @author  Tim Spain <timothy.spain@nersc.no>
 */

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "include/ModelArrayAccessor.hpp"
#include "include/ModelComponent.hpp"

#include <stdexcept>

namespace Nextsim {

inline constexpr TextTag LAZY_REFERENCE_TEST = "LAZY_REFERENCE_TEST";

// (Ab)use the exception mechanism to inform doctest that things are working correctly internally.
class HappyExcept : public std::runtime_error {
    using std::runtime_error::runtime_error;
};

class Module1 : public ModelComponent {
public:
    Module1() { }
    std::string getName() const override { return "Module1"; }
    void setData(const ModelState::DataMap& st) override
    {
        throw(HappyExcept(std::string("setData for ") + getName()));
    }
};

class ModuleSupplyAndWait : public ModelComponent {
public:
    ModuleSupplyAndWait()
        : hiceAccessor(getStore(), RO)
        , cice_refAccessor(getStore())
    {
    }
    void setData(const ModelState::DataMap& ms) override { hiceAccessor.getHostRW()[0] = hiceData; }
    std::string getName() const override { return "SupplyAndWait"; }
    void appendStatePrognostic(ModelState& state) const override
    {
        state.addReference("hice", hiceAccessor);
    }

    const FloatType hiceData = 1.2;
    FloatType data() { return hiceAccessor.getHostRO()[0]; }
    FloatType refData() { return cice_refAccessor.getHostRO()[0]; }

private:
    ModelArrayAccessor<Shared::H_ICE_DG, RW> hiceAccessor;
    ModelArrayAccessor<Shared::C_ICE_DG> cice_refAccessor;
};

class ModuleRequestAndSupply : public ModelComponent {
public:
    ModuleRequestAndSupply()
        : ciceAccessor(getStore(), RO)
        , hice_refAccessor(getStore())
    {
    }
    void setData(const ModelState::DataMap& ms) override { ciceAccessor.getHostRW()[0] = ciceData; }
    std::string getName() const override { return "SupplyAndWait"; }
    void appendStatePrognostic(ModelState& state) const override
    {
        state.addReference("cice", ciceAccessor);
    }

    const FloatType ciceData = 0.6;
    FloatType data() { return ciceAccessor.getHostRO()[0]; }
    FloatType refData() { return hice_refAccessor.getHostRO()[0]; }

private:
    ModelArrayAccessor<Shared::C_ICE_DG, RW> ciceAccessor;
    ModelArrayAccessor<Shared::H_ICE_DG> hice_refAccessor;
};

TEST_SUITE_BEGIN("ModelComponent");
TEST_CASE("Test array registration")
{
    ModelArray::setDimensions(ModelArray::Type::H, { 1, 1 });
    ModuleSupplyAndWait saw;
    ModuleRequestAndSupply ras;

    REQUIRE(ras.data() == saw.refData());
    REQUIRE(saw.data() == ras.refData());
}

TEST_CASE("ModelState iterates over owned arrays")
{
    ModelArray::setDimensions(ModelArray::Type::H, { 1, 1 });
    ModelArray source(ModelArray::Type::H);
    ModelState state;

    state.data.emplace("field", source);

    CHECK(state.references.empty());
    state.forEachData([&state](const std::string&, const ModelArray& array) {
        CHECK(&array == &state.data.at("field"));
    });
}

TEST_CASE("ModelState resolves accessor references lazily")
{
    ModelArray::setDimensions(ModelArray::Type::H, { 1, 1 });
    const ModelArrayAccessor<LAZY_REFERENCE_TEST, RW> accessor(
        ModelComponent::getStore(), RW, ModelArray::Type::H);
    ModelState state;

    state.addReference("field", accessor);
    CHECK(&state.references.at("field").getHostRO() == &accessor.getHostRO());
}

TEST_CASE("Diagnostic state appending")
{
    class DiagnosticComponent : public ModelComponent {
    public:
        DiagnosticComponent()
            : field(fieldStore, RW, ModelArray::Type::H)
        {
            field.getHostRW().reinitialize();
        }

        std::string getName() const override { return "DiagnosticComponent"; }
        void setData(const ModelState::DataMap&) override { }
        void appendStateDiagnostic(ModelState& state) const override
        {
            state.addReference("field", field);
        }

        ModelArrayStore fieldStore;
        ModelArrayAccessor<LAZY_REFERENCE_TEST, RW> field;
    };

    ModelArray::setDimensions(ModelArray::Type::H, { 1, 1 });
    DiagnosticComponent component;
    ModelState state;
    component.appendStateDiagnostic(state);

    REQUIRE(state.references.count("field") == 1);
    CHECK(&state.references.at("field").getHostRO() == &component.field.getHostRO());
}

class ModuleSemiShared : public ModelComponent {
public:
    ModuleSemiShared()
        : qicAccessor(getStore(), RW)
        , qio_refAccessor(getStore())
    {
    }
    void setData(const ModelState::DataMap& ms) override { qicAccessor.getHostRW()[0] = qicData; }
    std::string getName() const override { return "SemiShared"; }
    void appendStatePrognostic(ModelState& state) const override
    {
        state.addReference("qic", qicAccessor);
    }

    const FloatType qicData = 123;
    FloatType data() { return qicAccessor.getHostRO()[0]; }
    FloatType refData() { return qio_refAccessor.getHostRO()[0]; }

private:
    ModelArrayAccessor<Shared::Q_IC, RW> qicAccessor;
    ModelArrayAccessor<Shared::Q_IO, RO> qio_refAccessor;
};

class ModuleShared : public ModelComponent {
public:
    ModuleShared()
        : qioAccessor(getStore(), RW)
        , qic_refAccessor(getStore())
    {
    }
    void setData(const ModelState::DataMap& ms) override { /*qio[0]; */ }
    std::string getName() const override { return "Shared"; }
    void appendStatePrognostic(ModelState& state) const override
    {
        state.addReference("qio", qioAccessor);
    }

    const FloatType qioData = 234;
    const FloatType qicData = 246;
    FloatType data() { return qioAccessor.getHostRO()[0]; }
    FloatType& refData() { return qic_refAccessor.getHostRW()[0]; }
    void setRefData() { qic_refAccessor.getHostRW()[0] = qicData; }

private:
    ModelArrayAccessor<Shared::Q_IO, RW> qioAccessor;
    ModelArrayAccessor<Shared::Q_IC, RW> qic_refAccessor;
};

TEST_CASE("Shared and semi-protected arrays")
{
    ModelArray::setDimensions(ModelArray::Type::H, { 1, 1 });

    ModuleSemiShared semi;
    ModuleShared share;

    REQUIRE(share.data() == semi.refData());
    REQUIRE(semi.data() == share.refData());

    share.refData() = share.qicData;

    REQUIRE(semi.data() == share.qicData);
}
TEST_SUITE_END();

} /* namespace Nextsim */
