/**
 * @file LineDistributed.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT distributed line.
 */

#pragma once

#include <array>
#include <cstddef>
#include <deque>
#include <optional>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributedData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#include <GridKit/Model/EMT/Operators/Shift/Delay/Delay.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `LineDistributed`
    enum class LineDistributedInternalVariables : size_t
    {
      i_ref1, ///< Reflected current of each conductor at terminal 1 [A]
      i_ref2, ///< Reflected current of each conductor at terminal 2 [A]
      i_inc1, ///< Incident current of each conductor at terminal 1 [A]
      i_inc2, ///< Incident current of each conductor at terminal 2 [A]
      y1,     ///< Memory states of the characteristic admittance at terminal 1
      y2,     ///< Memory states of the characteristic admittance at terminal 2
      h1,     ///< Memory states of the propagation toward terminal 1
      h2,     ///< Memory states of the propagation toward terminal 2
    };

    /// Polyphase distributed line with a phase assignment for each conductor
    template <typename scalar_type, typename index_type>
    class LineDistributed final : public Component<scalar_type, index_type>
    {
      using ComponentT  = Component<scalar_type, index_type>;
      using IdxT        = index_type;
      using RealT       = typename ComponentT::RealT;
      using RealVectorT = typename ComponentT::RealVectorT;
      using VectorFitT  = VectorFit<RealT, IdxT>;
      using DelayT      = Delay<RealT, IdxT>;

    public:
      using ModelDataT            = LineDistributedData<RealT, IdxT>;
      using InternalVariablesT    = LineDistributedInternalVariables;
      using BusesT                = LineDistributedBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = Utilities::EmptyEnum;
      using MonitorableVariablesT = LineDistributedMonitorableVariables;

      static constexpr const auto&      MANIFEST   = LINEDISTRIBUTED_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;

      explicit LineDistributed(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int allocate() override;
      int evaluateResidual() override;
      int evaluateJacobian() override;

      bool  hasHistory() const override;
      void  acceptStep(RealT t, bool restart) override;
      RealT nextArrival() const override;
      bool  applyArrival(RealT t) override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      /// One end of the line and the waves that arrive there
      struct Terminal
      {
        BusesT             bus;
        InternalVariablesT i_ref;
        InternalVariablesT i_inc;
        InternalVariablesT y;
        InternalVariablesT h;

        IdxT bus_offset{0};   ///< First external value of `bus`
        IdxT i_ref_offset{0}; ///< First local index of `i_ref`
        IdxT i_inc_offset{0}; ///< First local index of `i_inc`
        IdxT y_offset{0};     ///< First local index of `y`
        IdxT h_offset{0};     ///< First local index of `h`

        InitialValue<RealT> reflected{}; ///< Reflected current of each conductor
        InitialValue<RealT> incident{};  ///< Incident current of each conductor

        std::vector<DelayT> delays{}; ///< Travel time of each mode that arrives here
        RealVectorT         weight{}; ///< Weight of the present value of each mode, zero unless a step is longer than its delay
        RealVectorT         known{};  ///< Known part of the incident current of each conductor
      };

      static Model::ConfigurationChecks checkData(const ModelDataT& data);
      VectorFitData<RealT, IdxT>        phaseAdmittance(const ModelDataT& data) const;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);
      int  initialize(Terminal& terminal, const Terminal& other);
      void readDelays();

      /// The terminal at the other end of the line
      const Terminal& other(const Terminal& terminal) const
      {
        if (&terminal == &terminals_[0])
        {
          return terminals_[1];
        }
        return terminals_[0];
      }

      std::array<Terminal, 2> terminals_{{
          {BusesT::bus1, InternalVariablesT::i_ref1, InternalVariablesT::i_inc1, InternalVariablesT::y1, InternalVariablesT::h1},
          {BusesT::bus2, InternalVariablesT::i_ref2, InternalVariablesT::i_inc2, InternalVariablesT::y2, InternalVariablesT::h2},
      }};

      Model::ConfigurationChecks checks_; ///< Failed checks of the data
      VectorFitT                 yc_;     ///< Characteristic admittance from the phase voltages to the conductor currents
      std::deque<VectorFitT>     h_;      ///< Transfer function of each mode between conductors

      IdxT              num_phases_{0};     ///< Number of phases
      IdxT              num_conductors_{0}; ///< Number of conductors
      std::vector<IdxT> c_;                 ///< Phase of each conductor, from 0

      std::optional<RealT> read_time_;                ///< Time at which the delays were last read
      bool                 constant_partials_{false}; ///< Whether the stored partials are those of zero weights
    };
  } // namespace EMT
} // namespace GridKit
