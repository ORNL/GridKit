/**
 * @file SystemModel.hpp
 * @brief Optimal power flow system model.
 */

#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/OptimalPowerFlow/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/OptimalPowerFlow/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/Generator/Generator.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModelData.hpp>
#include <GridKit/Model/OptimizationEvaluator.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /**
     * @brief AC optimal power flow in Cartesian coordinates
     *
     * `allocate()` gives each component a contiguous block of the system
     * vectors. Each evaluation loops over the components, which gather,
     * evaluate, and scatter as described in ComponentImpl.hpp.
     *
     * @todo Address thread safety. Constraint and gradient scatters and the
     * derivative refill add to entries shared by devices at the same bus.
     *
     * @todo Replace the temporary STL containers of system-level data.
     */
    template <typename scalar_type, typename index_type>
    class SystemModel : public Component<scalar_type, index_type>
    {
      using ComponentT    = Component<scalar_type, index_type>;
      using EvaluatorT    = Model::OptimizationEvaluator<scalar_type, index_type>;
      using ScalarT       = scalar_type;
      using IdxT          = index_type;
      using RealT         = typename EvaluatorT::RealT;
      using RealVectorT   = typename EvaluatorT::RealVectorT;
      using IndexVectorT  = LinearAlgebra::Vector<IdxT, IdxT>;
      using CsrMatrixT    = typename EvaluatorT::CsrMatrixT;
      using BusT          = Bus<ScalarT, IdxT>;
      using Esdc1aT       = Exciter::Esdc1a<ScalarT, IdxT>;
      using GastPtiT      = Governor::GastPti<ScalarT, IdxT>;
      using GenClassicalT = GenClassical<ScalarT, IdxT>;
      using GeneratorT    = Generator<ScalarT, IdxT>;
      using GenrouT       = Genrou<ScalarT, IdxT>;
      using GensalT       = Gensal<ScalarT, IdxT>;
      using HygovT        = Governor::Hygov<ScalarT, IdxT>;
      using Ieeet1T       = Exciter::Ieeet1<ScalarT, IdxT>;
      using ReecbT        = Controller::Reecb<ScalarT, IdxT>;
      using RegcaT        = Converter::Regca<ScalarT, IdxT>;
      using RepcaT        = Controller::Repca<ScalarT, IdxT>;
      using SexsPtiT      = Exciter::SexsPti<ScalarT, IdxT>;
      using Tgov1T        = Governor::Tgov1<ScalarT, IdxT>;
      using Block         = typename ComponentT::Block;
      using CooBufferT    = typename ComponentT::CooBuffer;

      using EvaluatorT::f_;
      using EvaluatorT::g_;
      using EvaluatorT::g_lower_;
      using EvaluatorT::g_upper_;
      using EvaluatorT::gradient_;
      using EvaluatorT::hessian_;
      using EvaluatorT::jacobian_;
      using EvaluatorT::lambda_;
      using EvaluatorT::tag_;
      using EvaluatorT::x_;
      using EvaluatorT::x_lower_;
      using EvaluatorT::x_upper_;
      using EvaluatorT::z_lower_;
      using EvaluatorT::z_upper_;

    public:
      explicit SystemModel(const SystemModelData<RealT, IdxT>& data);
      explicit SystemModel(std::vector<std::unique_ptr<ComponentT>> components);

      Model::ConfigurationChecks verify() const override;

      int allocate() override;
      int tagInequality() override;
      int initialize() override;

      int evaluateObjective() override;
      int evaluateGradient() override;
      int evaluateConstraints() override;
      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      /// Bus by number, which views its solution after `allocate()`
      BusT* getBus(IdxT number);

      /// IEEE Type DC1A exciter by case-file `id`, which views its solution after `allocate()`
      Esdc1aT* getEsdc1a(const std::string& id);

      /// Gas turbine-governor by case-file `id`, which views its solution after `allocate()`
      GastPtiT* getGastPti(const std::string& id);

      /// Classical machine by case-file `id`, which views its solution after `allocate()`
      GenClassicalT* getGenClassical(const std::string& id);

      /// Generator by case-file `id`, which views its solution after `allocate()`
      GeneratorT* getGenerator(const std::string& id);

      /// Round-rotor machine by case-file `id`, which views its solution after `allocate()`
      GenrouT* getGenrou(const std::string& id);

      /// Salient-pole machine by case-file `id`, which views its solution after `allocate()`
      GensalT* getGensal(const std::string& id);

      /// Hydro turbine-governor by case-file `id`, which views its solution after `allocate()`
      HygovT* getHygov(const std::string& id);

      /// IEEE Type 1 exciter by case-file `id`, which views its solution after `allocate()`
      Ieeet1T* getIeeet1(const std::string& id);

      /// REECB electrical control by case-file `id`, which views its solution after `allocate()`
      ReecbT* getReecb(const std::string& id);

      /// REGCA converter by case-file `id`, which views its solution after `allocate()`
      RegcaT* getRegca(const std::string& id);

      /// REPCA plant control by case-file `id`, which views its solution after `allocate()`
      RepcaT* getRepca(const std::string& id);

      /// SEXS-PTI exciter by case-file `id`, which views its solution after `allocate()`
      SexsPtiT* getSexsPti(const std::string& id);

      /// Governor by case-file `id`, which views its solution after `allocate()`
      Tgov1T* getTgov1(const std::string& id);

    private:
      /// Component entries of one derivative matrix and the CSR entry of each
      struct Assembly
      {
        std::vector<const CooBufferT*> entries;
        IndexVectorT                   map_to_csr;
      };

      /// Variable of a component that gives a signal
      struct Signal
      {
        ComponentT* component{nullptr};
        Block       offset{};
      };

      void addBus(const BusData<RealT, IdxT>& data);

      template <typename ModelT, typename DataT>
      ModelT* addDevice(const DataT& data);

      /// Give each signal that `data` names from the internal variable of `device`
      template <typename ModelT, typename DataT>
      void addSignals(ModelT& device, const DataT& data);

      int compose();
      int bind(ComponentT& component, const Block& offset);
      int allocateDerivatives();

      std::unique_ptr<CsrMatrixT> assemble(IdxT rows, IdxT cols, Assembly& assembly) const;
      int                         refill(CsrMatrixT& matrix, const Assembly& assembly) const;

      /// Buses first, then devices
      std::vector<std::unique_ptr<ComponentT>> components_;

      /// Buses by number
      std::map<IdxT, BusT*> buses_;

      /// IEEE Type DC1A exciters by id
      std::map<std::string, Esdc1aT*> esdc1a_;

      /// Gas turbine-governors by id
      std::map<std::string, GastPtiT*> gastpti_;

      /// Classical machines by id
      std::map<std::string, GenClassicalT*> genclassical_;

      /// Generators by id
      std::map<std::string, GeneratorT*> generators_;

      /// Round-rotor machines by id
      std::map<std::string, GenrouT*> genrou_;

      /// Salient-pole machines by id
      std::map<std::string, GensalT*> gensal_;

      /// Hydro turbine-governors by id
      std::map<std::string, HygovT*> hygov_;

      /// IEEE Type 1 exciters by id
      std::map<std::string, Ieeet1T*> ieeet1_;

      /// REECB electrical controls by id
      std::map<std::string, ReecbT*> reecb_;

      /// REGCA converters by id
      std::map<std::string, RegcaT*> regca_;

      /// REPCA plant controls by id
      std::map<std::string, RepcaT*> repca_;

      /// SEXS-PTI exciters by id
      std::map<std::string, SexsPtiT*> sexspti_;

      /// Governors by id
      std::map<std::string, Tgov1T*> tgov1_;

      /// Signals by id
      std::map<IdxT, Signal> signals_;

      Assembly jacobian_assembly_;
      Assembly hessian_assembly_;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
