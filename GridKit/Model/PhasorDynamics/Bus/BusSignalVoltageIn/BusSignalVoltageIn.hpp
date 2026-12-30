/**
 * @file BusSignalVoltageIn.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Declaration of a bus whose voltage is set by input signals.
 */

#pragma once

#include <array>
#include <stdexcept>
#include <utility>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /*!
     * @brief Bus whose voltage is set by input signals.
     *
     * This is the mirror image of @ref BusSignalVoltageOut. The bus voltage
     * components _Vr_ and _Vi_ are read directly from signal inlets
     * `vr` and `vi` whenever Vr() or Vi() is called; the bus stores no
     * voltage of its own and never modifies it. Both voltage inlets are
     * mandatory: verify() reports an error for an inlet that is not
     * connected to a linked signal, and reading the voltage through an
     * unlinked inlet throws. No default voltage is ever used. The bus has
     * no unknowns and no equations (size() == 0, like @ref BusInfinite).
     * Components attached to the bus add their current injections to Ir()
     * and Ii(); the resulting sums are published on signal outlets `ir`
     * and `ii`.
     *
     * @note Signal ports have to be connected before allocate() is called, since
     *       the output signals are linked there.
     *
     * @warning The current sums are complete only after all attached
     *          components have evaluated their residuals. A consumer of the
     *          `ir` and `ii` signals must be evaluated after them.
     */
    template <typename scalar_type, typename index_type>
    class BusSignalVoltageIn : public BusBase<scalar_type, index_type>
    {
      using BusBase<scalar_type, index_type>::bus_id_;
      using BusBase<scalar_type, index_type>::size_;
      using BusBase<scalar_type, index_type>::nnz_;
      using BusBase<scalar_type, index_type>::y_indices_;
      using BusBase<scalar_type, index_type>::f_indices_;
      using BusBase<scalar_type, index_type>::coo_jac_;
      using BusBase<scalar_type, index_type>::monitor_;
      using BusBase<scalar_type, index_type>::allocated_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename BusBase<ScalarT, IdxT>::RealT;
      using CooMatrixT   = typename BusBase<ScalarT, IdxT>::CooMatrixT;
      using MonitorT     = typename BusBase<ScalarT, IdxT>::MonitorT;
      using ModelDataT   = BusData<RealT, IdxT>;
      using BusTypeT     = typename BusData<RealT, IdxT>::BusType;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;

    public:
      BusSignalVoltageIn();
      /// Initial voltage arguments are ignored; the voltage comes from signals.
      BusSignalVoltageIn(ScalarT Vr, ScalarT Vi);
      /// Initial voltage in `data` is ignored; the voltage comes from signals.
      BusSignalVoltageIn(const ModelDataT& data);
      virtual ~BusSignalVoltageIn();

      virtual int setBusID(IdxT) override final;
      virtual int allocate() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT rel_tol) override final;
      virtual int initialize() override final;
      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;

      virtual Model::ConfigurationChecks verify() const override final;

      virtual BusTypeT BusType() const override final
      {
        return BusTypeT::SIGNAL_VOLTAGE_IN;
      }

      /**
       * @brief Bus voltage, real component, read from the `vr` inlet.
       *
       * The BusBase interface requires a mutable reference, but the voltage
       * is owned by the signal source. Callers must not write through it.
       */
      virtual ScalarT& Vr() override final
      {
        return const_cast<ScalarT&>(std::as_const(*this).Vr());
      }

      virtual const ScalarT& Vr() const override final
      {
        return voltageInlet<BusSignalInputs::vr>("vr").readSignal();
      }

      /**
       * @brief Bus voltage, imaginary component, read from the `vi` inlet.
       *
       * See Vr() for the note on the mutable overload.
       */
      virtual ScalarT& Vi() override final
      {
        return const_cast<ScalarT&>(std::as_const(*this).Vi());
      }

      virtual const ScalarT& Vi() const override final
      {
        return voltageInlet<BusSignalInputs::vi>("vi").readSignal();
      }

      /// The voltage columns belong to the signal sources.
      std::array<IdxT, 2> getVoltageIndices() const override final
      {
        return {voltageInlet<BusSignalInputs::vr>("vr").signalVariableIndex(),
                voltageInlet<BusSignalInputs::vi>("vi").signalVariableIndex()};
      }

      std::array<IdxT, 2> getCurrentIndices() const override final
      {
        return {ir_index_, ii_index_};
      }

      virtual ScalarT& Ir() override final
      {
        return Ir_;
      }

      virtual const ScalarT& Ir() const override final
      {
        return Ir_;
      }

      virtual ScalarT& Ii() override final
      {
        return Ii_;
      }

      virtual const ScalarT& Ii() const override final
      {
        return Ii_;
      }

      SignalPortsT& getPorts()
      {
        return ports_;
      }

      const SignalPortsT& getPorts() const
      {
        return ports_;
      }

    private:
      /// Return the voltage inlet, throwing if it has no linked signal.
      template <BusSignalInputs input>
      const auto& voltageInlet(const char* name) const
      {
        const auto& port = ports_.in.template get<input>();
        if (!port.linked())
        {
          Log::error() << "BusSignalVoltageIn: voltage inlet " << name
                       << " read without a linked signal\n";
          throw std::runtime_error("BusSignalVoltageIn: voltage inlet has no linked signal");
        }
        return port;
      }

      ScalarT Ir_{0.0};
      ScalarT Ii_{0.0};

      void setIndices(IdxT& next) override final
      {
        ir_index_ = ports_.out.template get<BusSignalOutputs::ir>() ? next++ : INVALID_INDEX<IdxT>;
        ii_index_ = ports_.out.template get<BusSignalOutputs::ii>() ? next++ : INVALID_INDEX<IdxT>;
      }

      /// A standalone bus has no system-assigned current indices.
      IdxT ir_index_{INVALID_INDEX<IdxT>};
      IdxT ii_index_{INVALID_INDEX<IdxT>};

      /// Signal ports (inlets and outlets)
      SignalPortsT ports_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
