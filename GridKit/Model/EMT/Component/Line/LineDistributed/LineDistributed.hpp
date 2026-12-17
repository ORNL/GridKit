/**
 * @file LineDistributed.hpp
 * @brief EMT distributed line.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributedData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#include <GridKit/Model/EMT/Operators/Shift/Propagation/Propagation.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class LineDistributedSubmodels : size_t
    {
      yc1,
      yc2,
      h21,
      h12
    };

    /// Reciprocal line with independent admittance and propagation states at each terminal.
    template <typename scalar_type, typename index_type>
    class LineDistributed final : public Component<scalar_type, index_type>
    {
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using ComponentT   = Component<ScalarT, IdxT>;
      using RealT        = typename ComponentT::RealT;
      using InitialState = typename ComponentT::InitialState;
      using VectorFitT   = VectorFit<ScalarT, IdxT>;
      using PropagationT = Propagation<ScalarT, IdxT>;
      using Submodel     = LineDistributedSubmodels;

    public:
      using ModelDataT         = LineDistributedData<RealT, IdxT>;
      using InternalVariablesT = LineDistributedInternalVariables;
      using BusesT             = LineDistributedBuses;
      using InputsT            = LineDistributedInputs;
      using OutputsT           = LineDistributedOutputs;

      static constexpr std::string_view CLASS_NAME = LINEDISTRIBUTED_MANIFEST.class_name;

      explicit LineDistributed(const ModelDataT& data);
      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int allocate() override;
      int evaluateOutputs() override;

      template <typename T>
      void internalResidual(const T* y, const T*, const T* w, const T*, T* f) const;

      template <typename T>
      void externalResidual(const T*, const T*, const T* w, const T*, T* f) const;

      template <typename T>
      void output(OutputsT port, const T*, const T*, const T* w, const T*, T* f) const;

    private:
      struct Terminal
      {
        BusesT              bus;
        InternalVariablesT  ref;
        OutputsT            characteristic, incident;
        VectorFitT*         yc{};
        PropagationT*       incoming{};
        IdxT                bus_offset{};
        IdxT                i_ref_offset{};
        IdxT                yc_offset{};
        IdxT                i_inc_offset{};
        InitialValue<RealT> i_ref{}, i_c{}, i_inc{};
      };

      int initializeSignals(std::span<InitialState> state) override;

      template <typename T>
      T characteristic(const Terminal& end, IdxT k, const T* w) const;

      IdxT              num_phases_;
      IdxT              num_conductors_;
      std::vector<IdxT> c_; ///< Phase of each conductor, from 0
      bool              proper_, dimensions_;
      Terminal          terminal1_{BusesT::bus1, InternalVariablesT::i_ref1, OutputsT::i_c1, OutputsT::i_inc1};
      Terminal          terminal2_{BusesT::bus2, InternalVariablesT::i_ref2, OutputsT::i_c2, OutputsT::i_inc2};
    };
  } // namespace EMT
} // namespace GridKit
