/**
 * @file SystemModel.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system model.
 */

#pragma once

#include <cstdint>
#include <deque>
#include <map>
#include <memory>
#include <set>
#include <span>
#include <string>
#include <vector>

#include <GridKit/Model/ContributionMap.hpp>
#ifdef GRIDKIT_ENABLE_MPI
#include <GridKit/Parallel/Exchange.hpp>
#endif
#include <GridKit/Model/EMT/BusBase.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Saturation.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Model/EvaluationView.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace Model
  {
    template <typename scalar_type>
    class VariableMonitorController;
  }

  namespace EMT
  {
    /**
     * @brief EMT system of buses and devices
     *
     * Each bus owns its phase voltages and current balances. Devices publish
     * their variables through signals. The index maps define `gather` and
     * `scatter`.
     */
    template <typename scalar_type, typename index_type>
    class SystemModel : public Component<scalar_type, index_type>, public Model::EvaluationView<scalar_type>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::w_tag_;
      using Component<scalar_type, index_type>::y_indices_;
      using Component<scalar_type, index_type>::f_indices_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::h_indices_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using CsrMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CsrMatrixT;
      using ModelDataT = SystemModelData<RealT, IdxT>;
      using BusT       = BusBase<ScalarT, IdxT>;
      using ComponentT = Component<ScalarT, IdxT>;
      using View       = Model::TrialVector<ScalarT>;
      using MonitorT   = Model::VariableMonitorController<ScalarT>;

    public:
      enum class Network
      {
        explicit_devices,
        compact
      };
      explicit SystemModel(const ModelDataT& data, Network network = Network::explicit_devices);
      ~SystemModel() override;
#ifdef GRIDKIT_ENABLE_MPI
      void setExchange(Parallel::Exchange& exchange);
#endif

      /// Append a reader group, then release private buses after the last group in a partition.
      void append(const ModelDataT& group);
      void releaseBuses(std::span<const IdxT> interface_buses = {});

      int allocate() override;
      int initialize() override;

      Model::ConfigurationChecks verify() const override;
      int                        setIndices() override;
      void                       setSystemBase(RealT freq, RealT va) override;

      const Model::VariableMonitorBase* getMonitor() const override;

      void initializeMonitor();
      int  addMonitorSink(const Model::VariableMonitorBase::SinkSpec& spec);
      void startMonitor() override;
      void stopMonitor() override;
      bool monitoring() const override;
      void printMonitoredVariables() const override;

      int  tagDifferentiable() override;
      int  setAbsoluteTolerance(RealT rel_tol) override;
      void gather();
      void scatter();
      int  evaluateResidual() override;
      int  evaluateJacobian() override;
      int  evaluateRootsAt(Model::TrialVector<const ScalarT> y, ScalarT* roots) override;
      int  evaluateResidualAt(View y, View yp, View f, const std::function<void()>& wait = {}) override;
      int  evaluateJacobianAt(View y, View yp, ScalarT* values) override;

      IdxT nnz() override
      {
        return csr_jac_ ? csr_jac_->getNnz() : 0;
      }

      CsrMatrixT* getCsrJacobian() const override
      {
        return csr_jac_.get();
      }

      void updateTime(RealT t, RealT a) override;

      /// New values for an open signal input at an event.
      struct InputChange
      {
        std::string        label;
        std::string        input;
        std::vector<RealT> values;
      };

      /// An actual switch opening, with phases numbered from one as in the case.
      struct Opening
      {
        std::string label;
        IdxT        phase;
        RealT       time;
      };

      std::span<const Opening> openings() const
      {
        return openings_;
      }

      bool set(std::span<const InputChange> changes);
      bool set(const std::string& label, const std::string& input, const std::vector<RealT>& values);

      IdxT sizeRoots() override;
      int  evaluateRoots(const ScalarT* y, RealT* roots) override;
      void applyRoots(const std::vector<bool>& crossed) override;

      bool  hasHistory() const override;
      void  setHistoryTolerance(RealT rel_tol, RealT abs_tol) override;
      void  acceptStep(RealT t, bool restart) override;
      RealT nextArrival() const override;
      bool  applyArrival(RealT t) override;

      BusT*       getBus(IdxT bus_id) const;
      ComponentT* getComponent(const std::string& label) const;

    private:
      void           addGroup(const ModelDataT& data);
      void           computeSize();
      size_t         partition_begin_{};
      std::set<IdxT> retained_buses_;
      void           stamp(ComponentT& device, const std::string& label);
      void           linearResidual(View y, View yp, View f, const std::function<void()>& wait) const;
      void           gather(View y, View yp);
      void           scatter(View f);
      template <typename Visit>
      int evaluateComponents(const Visit& visit);

      struct Trial
      {
        ComponentT& device;
        ScalarT *   y, *yp, *f;
        Trial(ComponentT& device, View y, View yp, View f);
        ~Trial();
      };

      struct Stamp
      {
        uint32_t row, column;
        RealT    value, rate;
      };

      struct State
      {
        IdxT  index;
        RealT value, rate, tolerance;
      };

      Network                              network_;
      std::vector<IdxT>                    offsets_, bus_offsets_;
      std::deque<Stamp>                    stamps_;
      std::deque<State>                    initial_;
      std::vector<RealT>                   linear_y_, linear_yp_;
      std::vector<Saturation<RealT, IdxT>> saturations_;
      RealT                                tolerance_{ONE<RealT>};
      bool                                 initialized_{false};
      int                                  bindChildren();
      int                                  checkInitialResidual();
      int                                  evaluateCooJacobians(View y, View yp);
      void                                 constructCsr();

      std::vector<std::unique_ptr<BusT>>       buses_;
      std::vector<std::unique_ptr<ComponentT>> components_;
      std::vector<ComponentT*>                 histories_;
      std::vector<std::string>                 component_labels_;

      std::map<IdxT, BusT*>              buses_by_id_;
      std::map<std::string, ComponentT*> devices_;

      std::unique_ptr<CsrMatrixT>                csr_jac_;
      Signals::SignalConnectorSet<ScalarT, IdxT> signals_;

      struct PendingOpening
      {
        IdxT        current;
        std::string label;
        IdxT        phase;
      };

      void                           openPhase(IdxT input, PendingOpening& opening);
      std::map<IdxT, PendingOpening> pending_openings_;
      std::vector<Opening>           openings_;

      struct RowBlock
      {
        IdxT first, last;
      };

      std::vector<RowBlock> row_blocks_;
      size_t                interior_blocks_{};
      std::vector<int>      status_;

#ifdef GRIDKIT_ENABLE_MPI
      Parallel::Exchange* exchange_{};
#endif
      struct Partial
      {
        const ComponentT* component;
        IdxT              entry;
      };

      Model::ContributionMap<IdxT>          coupling_;
      Model::ContributionMap<IdxT, Partial> partials_;

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
