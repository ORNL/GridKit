#pragma once

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>

namespace GridKit
{
  namespace Model
  {
    template <typename scalar_type>
    class VariableMonitorController;
  }

  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    struct SystemModelData;

    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename, typename>
    class BusPort;

    template <typename scalar_type, typename index_type>
    class Branch;

    /**
     * @brief Prototype for a system model class
     *
     * This class maps component data to system data and implements
     * Model::Evaluator for the system model. This is still work in
     * progress and code is not optimized.
     *
     * Subsystems own their buses and devices and may connect to the parent's
     * buses (external buses). A system with subsystems contains only buses
     * and subsystems. Only the top-level system allocates storage.
     *
     * evaluateJacobian() on the top-level system assembles the system Jacobian.
     * On a subsystem, it assembles the contributions of the subsystem's buses
     * and devices in global indices, of size offset() + size().
     *
     * @todo Address thread safety for the system model methods.
     *
     */
    template <typename scalar_type, typename index_type>
    class SystemModel : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::parent_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::y_indices_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::f_indices_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::csr_jac_;
      using Component<scalar_type, index_type>::map_to_csr_;
      using Component<scalar_type, index_type>::allocated_;

    private:
      using ScalarT             = scalar_type;
      using IdxT                = index_type;
      using RealT               = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using CsrMatrixT          = typename Model::Evaluator<ScalarT, IdxT>::CsrMatrixT;
      using CooMatrixT          = typename Model::Evaluator<ScalarT, IdxT>::CooMatrixT;
      using BusT                = BusBase<ScalarT, IdxT>;
      using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
      using SignalConnectorT    = SignalConnectorSetT::SignalConnectorT;
      using ComponentT          = Component<ScalarT, IdxT>;
      using BranchT             = Branch<ScalarT, IdxT>;
      using MonitorT            = Model::VariableMonitorController<ScalarT>;

    public:
      SystemModel();

      SystemModel(const SystemModelData<RealT, IdxT>& data);

      SystemModel(const SystemModelData<RealT, IdxT>& data,
                  const std::vector<BusT*>&           external_buses);

      virtual ~SystemModel();

      int setGridKitComponentID(IdxT component_id) override;

      int allocate() override;
      int initialize() override;

      Model::ConfigurationChecks verify() const override;
      int                        setIndices() override;

      bool hasJacobian() override;

      void initializeMonitor();
      int  addMonitorSink(const Model::VariableMonitorBase::SinkSpec& spec);
      void startMonitor() override;
      void stopMonitor() override;
      bool monitoring() const override;
      void printMonitoredVariables() const override;

      int  tagDifferentiable() override;
      int  setAbsoluteTolerance(RealT rel_tol) override;
      void gather() override;
      void scatter() override;
      int  evaluateResidual() override;
      int  evaluateJacobian() override;

      void updateTime(RealT t, RealT a) override;

      void addBus(BusT* bus);
      void addComponent(ComponentT* component, const std::string& label = "");
      void addSubsystem(SystemModel* subsystem);

      void setSystemBase(RealT freq_system_base, RealT va_system_base);

      BusT*             getBus(IdxT bus_id);
      SignalConnectorT* getSignalConnector(IdxT signal_id);
      ComponentT*       getComponent(IdxT gridkit_component_id);
      ComponentT*       getComponent(const std::string& label);
      BranchT*          getBranch(const std::string& id);

      IdxT               numBuses() const;
      IdxT               getBusId(IdxT gridkit_bus_id) const;
      IdxT               numComponents() const;
      const std::string& getComponentLabel(IdxT gridkit_component_id) const;
      IdxT               numSubsystems() const;
      SystemModel*       getSubsystem(IdxT index);
      IdxT               offset() const;

      const std::vector<BusT*>& getExternalBuses() const;

    private:
      friend class BusPort<ScalarT, IdxT>;

      BusT*                  findBus(IdxT bus_id);
      SignalConnectorT*      findSignalConnector(IdxT signal_id);
      ComponentT*            findComponent(const std::string& label);
      void                   checkUniqueIds(Model::ConfigurationChecks& checks) const;
      static constexpr RealT REST_TOLERANCE = static_cast<RealT>(1.0e-6);
      int                    initializeComponents();
      void                   warnIfNotAtRest() const;

      IdxT computeSize();
      void bindChildren(IdxT global_offset, IdxT& next_signal);
      void addMonitorsTo(MonitorT& monitor) const;
      int  evaluateInternalResidual();
      int  evaluateCooJacobians();

      std::vector<BusT*>        buses_;
      std::vector<BusT*>        residual_buses_;
      SignalConnectorSetT       signal_connectors_;
      std::vector<ComponentT*>  components_;
      std::vector<SystemModel*> subsystems_;

      struct CurrentSum
      {
        ScalarT*                                     value{nullptr};
        std::vector<std::pair<IdxT, const ScalarT*>> terms;

        void evaluate() const
        {
          *value = ZERO<RealT>;
          for (const auto& [index, term] : terms)
          {
            *value += *term;
          }
        }
      };

      /// Each level reads solver variables and outputs of earlier levels.
      struct Level
      {
        std::vector<ComponentT*>       components;
        std::vector<ComponentT*>       producers;
        std::vector<const CurrentSum*> currents;
      };

      std::vector<Level>         levels_;
      std::map<IdxT, CurrentSum> current_sums_;

      // Each CSR contribution is a product of one or more component derivatives.
      std::vector<const RealT*> jacobian_factors_;
      std::vector<size_t>       jacobian_offsets_;

      /// Component labels (device class and case-file ID), by gridkit_component_id
      std::vector<std::string> component_labels_;

      /// Map between component label and gridkit_component_id
      std::map<std::string, IdxT> gridkit_component_indices_;

      std::map<IdxT, IdxT>  gridkit_bus_indices_;    ///< Map between gridkit_bus_id and bus_id
      std::map<IdxT, BusT*> external_buses_;         ///< Parent's buses by bus_id, not owned
      std::vector<BusT*>    ordered_external_buses_; ///< External buses in construction order, not owned

      std::string id_;        ///< Subsystem ID from the input data, empty if none
      IdxT        offset_{0}; ///< Global index of this system's first variable
      bool        scattering_{false};
      bool        owns_components_{false};

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    }; // class SystemModel

  } // namespace PhasorDynamics
} // namespace GridKit
