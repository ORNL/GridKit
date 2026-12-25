/**
 * @file SystemModel.hpp
 * @brief Optimal power flow system model.
 */

#pragma once

#include <initializer_list>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/Generator/Generator.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/SCRX/Scrx.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENSAL/Gensal.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Stabilizer/IEEEST/Ieeest.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModelData.hpp>
#include <GridKit/Model/OptimizationEvaluator.hpp>
#include <GridKit/Model/Signal/SignalSet.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /**
     * @brief AC optimal power flow in Cartesian coordinates
     *
     * Each component has a contiguous block of the system vectors, in the order
     * in which the components are added, followed by one variable for each open
     * signal input. Each evaluation loops over the components, which gather,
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
      using GeneratorT    = Generator<ScalarT, IdxT>;
      using LoadT         = Load<ScalarT, IdxT>;
      using GenrouT       = PhasorSteadyState::Genrou<ScalarT, IdxT>;
      using GensalT       = PhasorSteadyState::Gensal<ScalarT, IdxT>;
      using GenClassicalT = PhasorSteadyState::GenClassical<ScalarT, IdxT>;
      using Tgov1T        = PhasorSteadyState::Tgov1<ScalarT, IdxT>;
      using GastPtiT      = PhasorSteadyState::GastPti<ScalarT, IdxT>;
      using HygovT        = PhasorSteadyState::Hygov<ScalarT, IdxT>;
      using SexsPtiT      = PhasorSteadyState::SexsPti<ScalarT, IdxT>;
      using Ieeet1T       = PhasorSteadyState::Ieeet1<ScalarT, IdxT>;
      using Esdc1aT       = PhasorSteadyState::Esdc1a<ScalarT, IdxT>;
      using ScrxT         = PhasorSteadyState::Scrx<ScalarT, IdxT>;
      using IeeestT       = PhasorSteadyState::Ieeest<ScalarT, IdxT>;
      using RegcaT        = PhasorSteadyState::Regca<ScalarT, IdxT>;
      using ReecbT        = PhasorSteadyState::Reecb<ScalarT, IdxT>;
      using RepcaT        = PhasorSteadyState::Repca<ScalarT, IdxT>;
      using SignalT       = Model::Signal<IdxT>;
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

      void setSystemBase(RealT va_system_base) override;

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

      /// Generator by case-file `id`, which views its solution after `allocate()`
      GeneratorT* getGenerator(const std::string& id);

      /// Load by case-file `id`
      LoadT* getLoad(const std::string& id);

      /// Steady-state devices by case-file `id`
      GenrouT*       getGenrou(const std::string& id);
      GensalT*       getGensal(const std::string& id);
      GenClassicalT* getGenClassical(const std::string& id);
      Tgov1T*        getTgov1(const std::string& id);
      GastPtiT*      getGastPti(const std::string& id);
      HygovT*        getHygov(const std::string& id);
      SexsPtiT*      getSexsPti(const std::string& id);
      Ieeet1T*       getIeeet1(const std::string& id);
      Esdc1aT*       getEsdc1a(const std::string& id);
      ScrxT*         getScrx(const std::string& id);
      IeeestT*       getIeeest(const std::string& id);
      RegcaT*        getRegca(const std::string& id);
      ReecbT*        getReecb(const std::string& id);
      RepcaT*        getRepca(const std::string& id);

    private:
      /// Component entries of one derivative matrix and the CSR entry of each
      struct Assembly
      {
        std::vector<const CooBufferT*> entries;
        IndexVectorT                   map_to_csr;
      };

      template <typename ModelT>
      ModelT* addComponent(std::unique_ptr<ModelT> component);

      void addBus(const BusData<RealT, IdxT>& data);

      template <typename ModelT, typename DataT>
      ModelT* addDevice(const DataT& data);

      template <typename ModelT, typename DataT>
      void connectSignals(ModelT& device, const DataT& data, std::initializer_list<typename DataT::SignalInputs> fixed, RealT value);

      int compose();
      int bind(ComponentT& component);
      int allocateDerivatives();

      std::unique_ptr<CsrMatrixT> assemble(IdxT rows, IdxT cols, Assembly& assembly) const;
      int                         refill(CsrMatrixT& matrix, const Assembly& assembly) const;

      /// Buses first, then devices
      std::vector<std::unique_ptr<ComponentT>> components_;

      /// Buses by number
      std::map<IdxT, BusT*> buses_;

      /// Devices by id
      std::map<std::string, GeneratorT*>    generators_;
      std::map<std::string, LoadT*>         loads_;
      std::map<std::string, GenrouT*>       genrous_;
      std::map<std::string, GensalT*>       gensals_;
      std::map<std::string, GenClassicalT*> genclassicals_;
      std::map<std::string, Tgov1T*>        tgov1s_;
      std::map<std::string, GastPtiT*>      gastptis_;
      std::map<std::string, HygovT*>        hygovs_;
      std::map<std::string, SexsPtiT*>      sexsptis_;
      std::map<std::string, Ieeet1T*>       ieeet1s_;
      std::map<std::string, Esdc1aT*>       esdc1as_;
      std::map<std::string, ScrxT*>         scrxs_;
      std::map<std::string, IeeestT*>       ieeests_;
      std::map<std::string, RegcaT*>        regcas_;
      std::map<std::string, ReecbT*>        reecbs_;
      std::map<std::string, RepcaT*>        repcas_;

      /// Signals by number, each a variable of the device that outputs it
      Model::SignalSet<IdxT> signals_;

      /// Values of open inputs prescribed by the dynamic models
      std::vector<std::pair<IdxT, RealT>> defaults_;

      Assembly jacobian_assembly_;
      Assembly hessian_assembly_;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
