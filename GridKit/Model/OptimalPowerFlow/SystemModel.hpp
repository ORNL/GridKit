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
#include <GridKit/Model/OptimalPowerFlow/SystemModelData.hpp>
#include <GridKit/Model/OptimizationEvaluator.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>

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
      using ComponentT   = Component<scalar_type, index_type>;
      using EvaluatorT   = Model::OptimizationEvaluator<scalar_type, index_type>;
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename EvaluatorT::RealT;
      using RealVectorT  = typename EvaluatorT::RealVectorT;
      using IndexVectorT = LinearAlgebra::Vector<IdxT, IdxT>;
      using CsrMatrixT   = typename EvaluatorT::CsrMatrixT;
      using BusT         = Bus<ScalarT, IdxT>;
      using Block        = typename ComponentT::Block;
      using CooBufferT   = typename ComponentT::CooBuffer;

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

      /// Set the power base of the system and all its components [VA].
      void setSystemBase(RealT va_system_base);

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

      /**
       * @brief Device by case-file `id`, which views its solution after `allocate()`
       *
       * @throw std::out_of_range for an unknown device
       * @throw std::bad_cast for a device of another class
       */
      template <template <typename, typename> typename model_type>
      model_type<ScalarT, IdxT>* getDevice(const std::string& id)
      {
        return &dynamic_cast<model_type<ScalarT, IdxT>&>(*devices_.at(id));
      }

    private:
      /// Component entries of one derivative matrix and the CSR entry of each
      struct Assembly
      {
        std::vector<const CooBufferT*> entries;
        IndexVectorT                   map_to_csr;
      };

      template <typename model_type>
      model_type* addComponent(std::unique_ptr<model_type> component);

      void addBus(const BusData<RealT, IdxT>& data);

      template <typename model_type, typename data_type>
      void addDevice(const data_type& data);

      template <typename data_type>
      void addSignalOutputs(const data_type& data);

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
      std::map<std::string, ComponentT*> devices_;

      /// Signals by number, each a variable of the device that outputs it
      Signals::SignalConnectorSet<ScalarT, IdxT> signal_connectors_;

      Assembly jacobian_assembly_;
      Assembly hessian_assembly_;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
