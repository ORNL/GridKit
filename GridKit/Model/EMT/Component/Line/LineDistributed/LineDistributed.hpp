/**
 * @file LineDistributed.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT distributed line.
 */

#pragma once

#include <cstddef>
#include <deque>
#include <memory>
#include <vector>

#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributedData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#include <GridKit/Model/EMT/Operators/Shift/Delay/Delay.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Polyphase distributed line with one or more conductors per phase
    template <typename scalar_type, typename index_type>
    class LineDistributed final : public Device<scalar_type, index_type, LineDistributed, LineDistributedData>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::abs_tol_;

      using Device<scalar_type, index_type, LineDistributed, LineDistributedData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT = LineDistributedData<RealT, IdxT>;

      static constexpr const auto& MANIFEST = LINEDISTRIBUTED_MANIFEST;

    private:
      using VectorFitT = VectorFit<RealT, IdxT>;
      using DelayT     = Delay<RealT, IdxT>;
      using MonitorT   = Model::VariableMonitor<LineDistributed, LineDistributedData>;

    public:
      explicit LineDistributed(const ModelDataT& data);
      ~LineDistributed() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type>
      int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      template <typename value_type>
      int evaluateCouplingResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* h) const;

      bool  hasHistory() const override;
      void  setHistoryTolerance(RealT rel_tol, RealT abs_tol) override;
      void  acceptStep(RealT t, bool restart) override;
      RealT nextArrival() const override;
      bool  applyArrival(RealT t) override;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      IdxT                   num_phases_{0};     ///< Number of phases
      IdxT                   num_conductors_{0}; ///< Number of conductors
      std::vector<IdxT>      conductors_;        ///< Phase of each conductor, from 1
      VectorFitT             yc_;                ///< Characteristic admittance
      std::vector<RealT>     tau_;               ///< Travel time of each mode [s]
      std::deque<VectorFitT> modes_;             ///< Current propagation of each mode without its travel time
      std::vector<DelayT>    delays1_;           ///< Travel of each mode toward terminal 1
      std::vector<DelayT>    delays2_;           ///< Travel of each mode toward terminal 2
      bool                   stable_{true};      ///< Whether every pole has a negative real part and every coefficient `E` is zero

      bool weighted_partials_{false}; ///< Whether the partials contain the weight of a delay

      InitialValue<RealT> i_ref1_;
      InitialValue<RealT> i_ref2_;

      IdxT iref1_offset_{0}; ///< First entry of `IREF1` in `y` and `f`
      IdxT iref2_offset_{0}; ///< First entry of `IREF2` in `y` and `f`
      IdxT iinc1_offset_{0}; ///< First entry of `IINC1` in `y` and `f`
      IdxT iinc2_offset_{0}; ///< First entry of `IINC2` in `y` and `f`
      IdxT y1_offset_{0};    ///< First entry of `Y1` in `y` and `f`
      IdxT y2_offset_{0};    ///< First entry of `Y2` in `y` and `f`
      IdxT h1_offset_{0};    ///< First entry of `H1` in `y` and `f`
      IdxT h2_offset_{0};    ///< First entry of `H2` in `y` and `f`

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
