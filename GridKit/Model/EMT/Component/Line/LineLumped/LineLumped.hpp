/**
 * @file LineLumped.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT lumped line.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumpedData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `LineLumped`
    enum class LineLumpedInternalVariables : size_t
    {
      i12, ///< Series current from terminal 1 to terminal 2 [A]
      z,   ///< Memory states of the series impedance
      y1,  ///< Memory states of the shunt admittance at terminal 1
      y2,  ///< Memory states of the shunt admittance at terminal 2
    };

    /// Polyphase lumped line with a phase assignment for each conductor
    template <typename scalar_type, typename index_type>
    class LineLumped final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using VectorFitT = VectorFit<RealT, IdxT>;

    public:
      using ModelDataT            = LineLumpedData<RealT, IdxT>;
      using InternalVariablesT    = LineLumpedInternalVariables;
      using BusesT                = LineLumpedBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = LineLumpedSignalOutputs;
      using MonitorableVariablesT = LineLumpedMonitorableVariables;

      static constexpr const auto&      MANIFEST   = LINELUMPED_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::i12};

      explicit LineLumped(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      static Model::ConfigurationChecks checkData(const ModelDataT& data);
      VectorFitData<RealT, IdxT>        phaseShunt(const ModelDataT& data) const;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      InitialValue<RealT> i12_;
      InitialValue<RealT> shunt1_; ///< Shunt current injected into each phase at terminal 1
      InitialValue<RealT> shunt2_; ///< Shunt current injected into each phase at terminal 2

      Model::ConfigurationChecks checks_; ///< Failed checks of the data
      VectorFitT                 z_;      ///< Series impedance between conductors
      VectorFitT                 shunt_;  ///< Shunt admittance between phases at each terminal, empty if omitted

      IdxT              num_phases_{0};     ///< Number of phases
      IdxT              num_conductors_{0}; ///< Number of conductors
      std::vector<IdxT> c_;                 ///< Phase of each conductor, from 0

      IdxT i12_offset_{0};  ///< First local index of `i12`
      IdxT z_offset_{0};    ///< First local index of `z`
      IdxT y1_offset_{0};   ///< First local index of `y1`
      IdxT y2_offset_{0};   ///< First local index of `y2`
      IdxT bus1_offset_{0}; ///< First external value of `bus1`
      IdxT bus2_offset_{0}; ///< First external value of `bus2`
    };
  } // namespace EMT
} // namespace GridKit
