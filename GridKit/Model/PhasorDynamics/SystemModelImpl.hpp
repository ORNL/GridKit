#include <cassert>
#include <format>
#include <iostream>
#include <set>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusFactory.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageOut/BusSignalVoltageOut.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>

// Include all components
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Constructor for the system model
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel()
      : monitor_(std::make_unique<MonitorT>())
    {
    }

    /**
     * @brief Construct a new System Model object
     *
     * @param[in] data - Data structure with complete system data
     *
     * @pre SystemModelData contains consistent connectivity information
     * and physically meaningful model parameters.
     *
     * @post All component models in SystemModelData, including its
     * subsystems, are created, and correctly connected into the system model.
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data)
      : SystemModel(data, {})
    {
    }

    /**
     * @brief Construct a subsystem connected to its parent's buses (external buses)
     *
     * @param[in] data           - Subsystem data with the buses it owns
     * @param[in] external_buses - Parent's buses that subsystem devices may
     * use
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data,
                                                      const std::vector<BusT*>&           external_buses)
      : SystemModel()
    {
      using namespace Governor;
      using namespace Exciter;
      using namespace Stabilizer;
      using namespace Controller;
      using namespace Converter;

      owns_components_ = true;
      id_              = data.id;
      monitor_         = std::make_unique<MonitorT>(time_);

      // Store parsed system bases before constructing data-driven components.
      this->setSystemBase(data.freq_base, data.va_base);

      // Add signal nodes
      for (const auto& signaldata : data.signal)
      {
        signal_nodes_.add(signaldata);
      }

      // Add electrical buses
      for (const auto& busdata : data.bus)
      {
        BusBase<ScalarT, IdxT>* bus = BusFactory<ScalarT, IdxT>::create(busdata, signal_nodes_);
        addBus(bus);
      }

      // A repeated ID keeps the first bus. verify() reports the duplicate.
      for (auto* bus : external_buses)
      {
        if (external_buses_.emplace(bus->busID(), bus).second)
        {
          ordered_external_buses_.push_back(bus);
        }
      }

      // TODO: find a way to replace the use of this in bus port connection that
      //       does not involve externalizing the loop into the system model
      const auto lookup_bus = [this](IdxT bus_id)
      { return getBus(bus_id); };

      // Add REGCA converters
      for (const auto& regcadata : data.regca)
      {
        auto* regca = new Regca<ScalarT, IdxT>(regcadata);
        addComponent(regca, regcadata.label());
        regca->getBusPorts().connect(regcadata, lookup_bus);

        regca->getPorts().connect(regcadata, signal_nodes_);
      }

      // Add branches
      for (const auto& branchdata : data.branch)
      {
        auto* branch = new BranchT(branchdata);
        addComponent(branch, branchdata.label());
        branch->getBusPorts().connect(branchdata, lookup_bus);
      }

      // Add loads
      /// @todo Add loads to JSON parser
      for (const auto& loaddata : data.loadz)
      {
        auto* load = new LoadZ<ScalarT, IdxT>(loaddata);
        addComponent(load, loaddata.label());
        load->getBusPorts().connect(loaddata, lookup_bus);
      }

      // Add zip loads
      /// @todo Add zip loads to JSON parser
      for (const auto& loadzipdata : data.loadzip)
      {
        auto* loadzip = new LoadZIP<ScalarT, IdxT>(loadzipdata);
        addComponent(loadzip, loadzipdata.label());
        loadzip->getBusPorts().connect(loadzipdata, lookup_bus);
      }

      // Add GENROU generators
      for (const auto& gendata : data.genrou)
      {
        auto* gen = new Genrou<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_nodes_);
      }

      // Add GENSAL generators
      for (const auto& gendata : data.gensal)
      {
        auto* gen = new Gensal<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_nodes_);
      }

      // Add classical generators
      for (const auto& gendata : data.genclassical)
      {
        auto* gen = new GenClassical<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_nodes_);
      }

      // Add REECB after its current-command and feedback producers because
      // components initialize in insertion order.
      for (const auto& reecbdata : data.reecb)
      {
        auto* reecb = new Reecb<ScalarT, IdxT>(reecbdata);
        addComponent(reecb, reecbdata.label());
        reecb->getBusPorts().connect(reecbdata, lookup_bus);

        reecb->getPorts().connect(reecbdata, signal_nodes_);
      }

      // Add Tgov1 governors
      for (const auto& govdata : data.gov)
      {
        auto* gov = new Tgov1<ScalarT, IdxT>(govdata);
        addComponent(gov, govdata.label());

        gov->getPorts().connect(govdata, signal_nodes_);
      }

      // Add GASTPTI governors
      for (const auto& gastptidata : data.gastpti)
      {
        auto* gastpti = new GastPti<ScalarT, IdxT>(gastptidata);
        addComponent(gastpti, gastptidata.label());

        gastpti->getPorts().connect(gastptidata, signal_nodes_);
      }

      // Add HYGOV governors
      for (const auto& hygovdata : data.hygov)
      {
        auto* hygov = new Hygov<ScalarT, IdxT>(hygovdata);
        addComponent(hygov, hygovdata.label());

        hygov->getPorts().connect(hygovdata, signal_nodes_);
      }

      // Add IEEEST stabilizers before exciters that consume their output during
      // initialization.
      for (const auto& stabdata : data.stabilizer)
      {
        auto* stabilizer = new Ieeest<ScalarT, IdxT>(stabdata);
        addComponent(stabilizer, stabdata.label());
        stabilizer->getPorts().connect(stabdata, signal_nodes_);
      }

      for (const auto& excitedata : data.exciter)
      {
        auto* exciter = new Ieeet1<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_nodes_);
      }

      for (const auto& excitedata : data.esdc1a)
      {
        auto* exciter = new Esdc1a<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_nodes_);
      }

      for (const auto& excitedata : data.scrx)
      {
        auto* exciter = new Scrx<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_nodes_);
      }

      for (const auto& excitedata : data.sexspti)
      {
        auto* exciter = new SexsPti<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_nodes_);
      }

      // Add REPCA plant controllers after the signal producers they read at
      // initialization
      for (const auto& repcadata : data.repca)
      {
        auto* repca = new Repca<ScalarT, IdxT>(repcadata);
        addComponent(repca, repcadata.label());
        repca->getBusPorts().connect(repcadata, lookup_bus);

        repca->getPorts().connect(repcadata, signal_nodes_);
      }

      // Add constant signal sources
      for (const auto& srcdata : data.constant_source)
      {
        auto* source = new ConstantSignalSource<ScalarT, IdxT>(srcdata);
        addComponent(source, srcdata.label());
        source->getPorts().connect(srcdata, signal_nodes_);
      }

      // Add constant signal sources
      for (const auto& srcdata : data.function_source)
      {
        auto* source = new FunctionSignalSource<ScalarT, IdxT>(srcdata);
        addComponent(source, srcdata.label());
        source->getPorts().connect(srcdata, signal_nodes_);
      }

      // Add subsystems; they may use this system's buses and its external
      // buses. Added after devices, so devices above cannot use subsystem buses.
      if (!data.subsystems.empty())
      {
        std::vector<BusT*> visible_buses(external_buses);
        visible_buses.insert(visible_buses.end(), buses_.begin(), buses_.end());
        for (const auto& subsystem_data : data.subsystems)
        {
          auto subsystem = std::make_unique<SystemModel>(subsystem_data, visible_buses);
          addSubsystem(subsystem.get());
          subsystem.release();
        }
      }

      for (const auto& sink : data.monitor_sink)
      {
        monitor_->addSink(sink);
      }
    }

    /**
     * @brief Destructor for the system model
     *
     * If the SystemModel owns the components, it needs to delete them upon
     * destructor call.
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::~SystemModel()
    {
      if (owns_components_)
      {
        // Subsystem devices may hold this system's buses; delete them first.
        for (auto subsystem : subsystems_)
        {
          delete subsystem;
        }

        for (auto component : components_)
        {
          delete component;
        }

        for (auto bus : buses_)
        {
          delete bus;
        }
      }
    }

    /**
     * @brief Set component ID
     *
     * @note Should default to 0.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate system storage and bind buses and components to it.
     *
     * First sum the bus and component sizes, then allocate the system vectors
     * and bind each bus and component to its portion of those vectors.
     *
     * @pre Buses and components with nonzero size are unallocated or already
     * bound to external system storage.
     * @pre This system is not a subsystem.
     *
     * @throws std::runtime_error if storage allocation, child binding, model
     * verification, or initialization for sparse Jacobian discovery fails.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::allocate()
    {
      if (is_subsystem_)
      {
        Log::error() << "A subsystem is allocated by its top-level system\n";
        throw std::runtime_error("SystemModel allocation failed");
      }

      computeSize();

      // Allocate global vectors
      if (!allocated_)
      {
        // Topology changes invalidate the Jacobian sparsity pattern and COO-to-CSR map.
        delete csr_jac_;
        csr_jac_ = nullptr;

        delete[] map_to_csr_;
        map_to_csr_ = nullptr;

        nnz_ = 0;
        this->allocateVectors(size_);
      }

      if (y_.getSize() != size_
          || yp_.getSize() != size_
          || f_.getSize() != size_
          || abs_tol_.getSize() != size_)
      {
        Log::error() << "SystemModel vector sizes do not match the system size\n";
        throw std::runtime_error("SystemModel allocation failed");
      }

      bindChildren(0);

      // Verify component configuration
      if (!this->verifyAndLog())
      {
        throw std::runtime_error("SystemModel allocation failed");
      }

      // Signal input indices need all variable indices and a verified configuration
      if (this->setSignalIndices() != 0)
      {
        throw std::runtime_error("SystemModel allocation failed");
      }

      // Sparse-pattern discovery requires an initialized operating point. A failed
      // initialization aborts allocation before residual/Jacobian evaluation or
      // monitor startup.
      // @todo Replace with a sparsity analysis that sets the NNZ and allocates
      // the Jacobian without needing the Jacobian values.
      if (hasJacobian())
      {
        const int status = initialize();
        if (status != 0)
        {
          Log::error() << "System model initialization failed with status "
                       << status << '\n';
          throw std::runtime_error("SystemModel allocation failed");
        }
        evaluateResidual();
        evaluateJacobian();
      }

      initializeMonitor();
      startMonitor();

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Set and return the size of this system, including subsystems
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::computeSize()
    {
      size_ = 0;

      for (const auto& bus : buses_)
      {
        size_ += bus->size();
      }

      for (const auto& component : components_)
      {
        size_ += component->size();
      }

      for (const auto& subsystem : subsystems_)
      {
        size_ += subsystem->computeSize();
      }

      return size_;
    }

    /**
     * @brief Bind buses, components and subsystems to this system's vectors
     *
     * @param[in] global_offset - Global index of this system's first variable
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::bindChildren(IdxT global_offset)
    {
      offset_ = global_offset;

      // New indices invalidate a subsystem's Jacobian.
      if (is_subsystem_)
      {
        delete csr_jac_;
        csr_jac_ = nullptr;

        delete[] map_to_csr_;
        map_to_csr_ = nullptr;

        nnz_ = 0;
      }

      tag_.resize(size_);
      variable_indices_.resize(size_);
      residual_indices_.resize(size_);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, global_offset + j);
        this->setResidualIndex(j, global_offset + j);
      }

      IdxT offset = 0;

      for (const auto& bus : buses_)
      {
        const int bind_status = bus->bind(y_, yp_, f_, abs_tol_, offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind bus vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        if (bus->allocate() != 0)
        {
          Log::error() << "Failed to allocate bus data\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        for (IdxT j = 0; j < bus->size(); ++j)
        {
          bus->setVariableIndex(j, global_offset + offset + j);
          bus->setResidualIndex(j, global_offset + offset + j);
        }

        offset += bus->size();
      }

      for (const auto& component : components_)
      {
        const int bind_status = component->bind(y_, yp_, f_, abs_tol_, offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind component vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        if (component->allocate() != 0)
        {
          Log::error() << "Failed to allocate component data\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        for (IdxT j = 0; j < component->size(); ++j)
        {
          component->setVariableIndex(j, global_offset + offset + j);
          component->setResidualIndex(j, global_offset + offset + j);
        }

        offset += component->size();
      }

      for (const auto& subsystem : subsystems_)
      {
        const int bind_status = subsystem->bind(y_, yp_, f_, abs_tol_, offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind subsystem vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        subsystem->bindChildren(global_offset + offset);

        offset += subsystem->size();
      }

      if (offset != size_)
      {
        Log::error() << "Bound vector sizes do not match the system size\n";
        throw std::runtime_error("SystemModel allocation failed");
      }
    }

    /**
     * @brief Verify all components are configured correctly and IDs are unique
     *
     * Collects every problem reported by the components, each prefixed with
     * the component ID. passed() is true when all is well.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SystemModel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;

      // IDs are unique across a hierarchy, so only its top system checks them.
      if (!is_subsystem_)
      {
        checkUniqueIds(checks);
      }

      // Verify components
      for (const auto& component : components_)
      {
        const auto component_checks = component->verify();
        for (const auto& error : component_checks.errors())
        {
          checks.fail(std::format("component {}: {}", component->getGridKitComponentID(), error));
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        const auto subsystem_checks = subsystem->verify();
        for (const auto& error : subsystem_checks.errors())
        {
          checks.fail(std::format("subsystem {}: {}", subsystem->getGridKitComponentID(), error));
        }
      }

      return checks;
    }

    /**
     * @brief Set signal input indices of all components, including those
     * in subsystems.
     *
     * @pre All variable indices are assigned and the configuration is verified.
     *
     * Signal nodes belong to one system, so each signal source and its
     * inputs are in the same subsystem.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setSignalIndices()
    {
      int status = 0;

      for (const auto& component : components_)
      {
        if (component->setSignalIndices() != 0)
        {
          Log::error() << "Failed to set signal indices of component "
                       << component->getGridKitComponentID() << '\n';
          status = 1;
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        if (subsystem->setSignalIndices() != 0)
        {
          Log::error() << "Failed to set signal indices in subsystem "
                       << subsystem->getGridKitComponentID() << '\n';
          status = 1;
        }
      }

      return status;
    }

    /**
     * @brief Initialize buses first, then all the other components.
     *
     * @pre All buses and components must be allocated at this point.
     * @pre Bus variables are written before component variables in the
     * system variable vector.
     *
     * Buses must be initialized before other components, because other
     * components may write to buses during the initialization.
     *
     * Also, generators may write to control devices (e.g. governors,
     * exciters, etc.) during the initialization.
     *
     * @todo Implement writing to system vectors in a thread-safe way.
     *
     * @note Currently assuming each component stores variables contiguously in memory and
     * that these are simply concatenated in the global system.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initialize()
    {
      int status = 0;

      for (const auto& bus : buses_)
      {
        status += bus->initialize();
      }

      for (const auto& component : components_)
      {
        status += component->initialize();
      }

      // Subsystem devices need the external buses initialized above.
      for (const auto& subsystem : subsystems_)
      {
        status += subsystem->initialize();
      }

      if (!is_subsystem_)
      {
        this->storeParameters();
      }

      y_.setDataUpdated();
      yp_.setDataUpdated();

      // For DependencyTracking::Variable, set variable numbers at the top level
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        if (!is_subsystem_)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }
      }

      return status;
    }

    /**
     * @brief Add monitors from buses and components and start monitor
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::initializeMonitor()
    {
      addMonitorsTo(*monitor_);
    }

    /**
     * @brief Add monitors from buses, components and subsystems to `monitor`
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addMonitorsTo(MonitorT& monitor) const
    {
      for (const auto* bus : buses_)
      {
        auto* mon = bus->getMonitor();
        if (mon && !mon->empty())
        {
          monitor.addMonitor(mon);
        }
      }

      for (const auto* component : components_)
      {
        auto* mon = component->getMonitor();
        if (mon && !mon->empty())
        {
          monitor.addMonitor(mon);
        }
      }

      for (const auto* subsystem : subsystems_)
      {
        subsystem->addMonitorsTo(monitor);
      }
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::startMonitor()
    {
      monitor_->start();
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::stopMonitor()
    {
      monitor_->stop();
    }

    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::monitoring() const
    {
      return !monitor_->empty();
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::printMonitoredVariables() const
    {
      monitor_->print();
    }

    /**
     * @todo Tagging differential variables
     *
     * Identify what variables in the system of differential-algebraic
     * equations are differential variables, i.e. their derivatives
     * appear in the equations.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::tagDifferentiable()
    {
      // Set initial values for global solution vectors; tag_ starts at offset_
      for (const auto& bus : buses_)
      {
        bus->tagDifferentiable();
        for (IdxT j = 0; j < bus->size(); ++j)
        {
          tag_[bus->getVariableIndex(j) - offset_] = bus->tag()[j];
        }
      }

      for (const auto& component : components_)
      {
        component->tagDifferentiable();
        for (IdxT j = 0; j < component->size(); ++j)
        {
          tag_[component->getVariableIndex(j) - offset_] = component->tag()[j];
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->tagDifferentiable();
        for (IdxT j = 0; j < subsystem->size(); ++j)
        {
          tag_[subsystem->getVariableIndex(j) - offset_] = subsystem->tag()[j];
        }
      }

      return 0;
    }

    /**
     * @brief Compute the absolute tolerance for each variable in the model
     *
     * @param rel_tol The relative tolerance which can be used to pick the
     *        absolute tolerance.
     * @return int 0 if successful, non-zero otherwise.
     *
     * This represents a "noise" level close to zero for which pure relative
     * error cannot be used.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      for (const auto& bus : buses_)
      {
        bus->setAbsoluteTolerance(rel_tol);
      }

      for (const auto& component : components_)
      {
        component->setAbsoluteTolerance(rel_tol);
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->setAbsoluteTolerance(rel_tol);
      }

      abs_tol_.setDataUpdated();

      return 0;
    }

    /**
     * @brief Compute system residual vector
     *
     * Buses and components read and write their bound system-vector slices
     * directly.
     *
     * @warning Residuals must be computed for buses, before component
     * residuals are computed. Buses own residuals for currents
     * Ir and Ii, but the contributions to these residuals come
     * from components. Buses assign their residual values, while components
     * add to those values by in-place addition. This is why (for now) bus
     * residuals need to be computed first.
     * For the same reason, external buses are evaluated before subsystems.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateResidual()
    {
      for (const auto& bus : buses_)
      {
        bus->evaluateResidual();
      }

      for (const auto& component : components_)
      {
        component->evaluateResidual();
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->evaluateResidual();
      }

      f_.setDataUpdated();

      return 0;
    }

    /**
     * @brief Addresses of the parameters of every component
     */
    template <typename scalar_type, typename index_type>
    std::vector<typename SystemModel<scalar_type, index_type>::RealT*>
    SystemModel<scalar_type, index_type>::parameters()
    {
      std::vector<RealT*> result;

      for (const auto& component : components_)
      {
        const auto parameters = component->parameters();
        result.insert(result.end(), parameters.begin(), parameters.end());
      }

      for (const auto& subsystem : subsystems_)
      {
        const auto parameters = subsystem->parameters();
        result.insert(result.end(), parameters.begin(), parameters.end());
      }

      return result;
    }

    /**
     * @brief Compute the derived constants of every component
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setDerivedParameters()
    {
      for (const auto& component : components_)
      {
        component->setDerivedParameters();
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->setDerivedParameters();
      }
    }

    /**
     * @brief Set the signal whose time integral is the objective
     *
     * @pre The system is allocated.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setObjective(IdxT signal_id)
    {
      squared_objective_ = false;
      bindObjective({signal_id});
    }

    /**
     * @brief Set the signals whose sum of squares, integrated over time, is the objective
     *
     * @pre The system is allocated.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSquaredObjective(const std::vector<IdxT>& signal_ids)
    {
      squared_objective_ = true;
      bindObjective(signal_ids);
    }

    /**
     * @brief Find the objective signals and allocate the adjoint system
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::bindObjective(const std::vector<IdxT>& signal_ids)
    {
      objective_.clear();
      for (const IdxT signal_id : signal_ids)
      {
        auto* node = getSignalNode(signal_id);
        if (!node->linked() || node->getVariableIndex() == INVALID_INDEX<IdxT>)
        {
          Log::error() << "Signal " << signal_id << " is not a system variable\n";
          throw std::runtime_error("SystemModel::bindObjective failed");
        }
        objective_.push_back(node);
      }

      g_.resize(1);
      yB_.resize(size_);
      ypB_.resize(size_);
      fB_.resize(size_);
      gB_.resize(this->sizeParams());
      bindAdjoint(yB_, gB_, 0, 0);
    }

    /**
     * @brief Bind the adjoint variables and integrand of every bus and component
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::bindAdjoint(VectorT& yB, VectorT& gB, IdxT offset, IdxT param_offset)
    {
      param_offset_ = param_offset;

      for (const auto& bus : buses_)
      {
        bus->bindAdjoint(yB, offset);
        offset += bus->size();
      }

      for (const auto& component : components_)
      {
        component->bindAdjoint(yB, gB, offset, param_offset);
        offset       += component->size();
        param_offset += component->sizeParams();
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->bindAdjoint(yB, gB, offset, param_offset);
        offset       += subsystem->size();
        param_offset += subsystem->sizeParams();
      }
    }

    /**
     * @brief Number of objectives
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::sizeQuadrature()
    {
      return g_.getSize();
    }

    /**
     * @brief Evaluate the sum of the objective signals or of their squares
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateIntegrand()
    {
      ScalarT sum{};
      for (const auto* node : objective_)
      {
        const ScalarT value = node->read();
        if (squared_objective_)
        {
          sum += value * value;
        }
        else
        {
          sum += value;
        }
      }

      g_.getData()[0] = sum;
      g_.setDataUpdated();
      return 0;
    }

    /**
     * @brief Set zero terminal values and store dF/dyp
     *
     * @pre y() and yp() hold the forward solution at the final time.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initializeAdjoint()
    {
      if (csr_jac_ == nullptr || objective_.empty())
      {
        Log::error() << "The adjoint system requires a Jacobian and an objective signal\n";
        return 1;
      }

      yB_.setToZero();
      ypB_.setToZero();
      storeDfDyp();
      return 0;
    }

    /**
     * @brief Store dF/dyp on the entries of the Jacobian
     *
     * The Jacobian is dF/dy + alpha dF/dyp with a constant dF/dyp, so dF/dyp is
     * its change from alpha = 0 to alpha = 1.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::storeDfDyp()
    {
      const RealT* jacobian = csr_jac_->getValues();

      evaluateResidual();
      updateTime(time_, ONE<RealT>);
      evaluateJacobian();
      dfdyp_.assign(jacobian, jacobian + csr_jac_->getNnz());

      updateTime(time_, ZERO<RealT>);
      evaluateJacobian();
      for (auto& value : dfdyp_)
      {
        value -= *jacobian++;
      }
    }

    /**
     * @brief Evaluate (dF/dyp)^T ypB - (dF/dy)^T yB + (dg/dy)^T
     *
     * @pre updateTime() has set alpha to zero.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateAdjointResidual()
    {
      evaluateResidual();
      evaluateJacobian();

      const IdxT*    rows = csr_jac_->getRowData();
      const IdxT*    cols = csr_jac_->getColData();
      const RealT*   dfdy = csr_jac_->getValues();
      const ScalarT* yB   = yB_.getData();
      const ScalarT* ypB  = ypB_.getData();

      fB_.setToZero();
      ScalarT* fB = fB_.getData();
      for (IdxT row = 0; row < size_; ++row)
      {
        for (IdxT i = rows[row]; i < rows[row + 1]; ++i)
        {
          fB[cols[i]] += dfdyp_[i] * ypB[row] - dfdy[i] * yB[row];
        }
      }
      for (const auto* node : objective_)
      {
        if (squared_objective_)
        {
          fB[node->getVariableIndex()] += TWO<RealT> * node->read();
        }
        else
        {
          fB[node->getVariableIndex()] += ONE<RealT>;
        }
      }

      fB_.setDataUpdated();
      return 0;
    }

    /**
     * @brief Evaluate -(dF/dp)^T yB, component by component
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      if (!is_subsystem_)
      {
        // The components read the bus and signal values of the last residual.
        evaluateResidual();
        gB_.setToZero();
      }

      for (const auto& component : components_)
      {
        component->evaluateAdjointIntegrand();
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->evaluateAdjointIntegrand();
      }

      gB_.setDataUpdated();
      return 0;
    }

    /**
     * @brief Components of this system and of its subsystems
     */
    template <typename scalar_type, typename index_type>
    std::vector<typename SystemModel<scalar_type, index_type>::ComponentT*>
    SystemModel<scalar_type, index_type>::collectComponents() const
    {
      std::vector<ComponentT*> result = components_;
      for (const auto& subsystem : subsystems_)
      {
        const auto components = subsystem->collectComponents();
        result.insert(result.end(), components.begin(), components.end());
      }
      return result;
    }

    /**
     * @brief Select the parameters with sensitivities by their positions in param()
     *
     * @pre The objective is set.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSensitivityParameters(const std::vector<IdxT>& parameters)
    {
      sensitivity_parameters_ = parameters;
      sensitivity_rows_.clear();
      all_components_ = collectComponents();

      // The adjoint Hessian has a row for each entry of y, yp, and the selected parameters.
      const IdxT num_rows = 2 * size_ + sizeSensitivity();
      dz_.assign(num_rows * sizeSensitivity(), ScalarT{});
      hdz_.assign(num_rows * sizeSensitivity(), ScalarT{});

      for (auto* component : all_components_)
      {
        const IdxT offset      = component->getParameterOffset();
        const auto real_params = component->parameters();

        std::vector<IdxT> indices;
        for (IdxT k = 0; k < sizeSensitivity(); ++k)
        {
          if (parameters[k] >= offset && parameters[k] < offset + real_params.size())
          {
            if (real_params[parameters[k] - offset] == nullptr)
            {
              throw std::invalid_argument("SystemModel: a flag or an unused parameter has no sensitivity");
            }
            indices.resize(real_params.size(), INVALID_INDEX<IdxT>);
            indices[parameters[k] - offset] = 2 * size_ + k;
          }
        }
        component->setAdjointHessianIndices(size_, indices);

        if (!indices.empty())
        {
          auto*                jacobian = component->getCooJacobian();
          const std::set<IdxT> rows(jacobian->getRowData(), jacobian->getRowData() + jacobian->getNnz());
          sensitivity_rows_.push_back({component, {rows.begin(), rows.end()}});
        }
      }
    }

    /**
     * @brief Number of parameters with sensitivities
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::sizeSensitivity()
    {
      return static_cast<IdxT>(sensitivity_parameters_.size());
    }

    /**
     * @brief Store dF/dyp for the current parameters
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initializeSensitivity()
    {
      storeDfDyp();
      return 0;
    }

    /**
     * @brief Evaluate dF/dy yS + dF/dyp ypS + dF/dp
     *
     * @pre updateTime() has set alpha to zero.
     * @post yB() is zero.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateSensitivityResidual(const std::vector<const ScalarT*>& yS,
                                                                          const std::vector<const ScalarT*>& ypS,
                                                                          const std::vector<ScalarT*>&       fS)
    {
      evaluateResidual();
      evaluateJacobian();

      const IdxT*  rows = csr_jac_->getRowData();
      const IdxT*  cols = csr_jac_->getColData();
      const RealT* dfdy = csr_jac_->getValues();

      for (size_t k = 0; k < fS.size(); ++k)
      {
        for (IdxT row = 0; row < size_; ++row)
        {
          ScalarT sum{};
          for (IdxT i = rows[row]; i < rows[row + 1]; ++i)
          {
            sum += dfdy[i] * yS[k][cols[i]] + dfdyp_[i] * ypS[k][cols[i]];
          }
          fS[k][row] = sum;
        }
      }

      // The adjoint integrand is -(dF/dp)^T yB, so a unit yB gives a row of dF/dp.
      yB_.setToZero();
      ScalarT*       yB = yB_.getData();
      const ScalarT* gB = gB_.getData();
      for (const auto& [component, component_rows] : sensitivity_rows_)
      {
        for (const IdxT row : component_rows)
        {
          gB_.setToZero();
          yB[row] = ONE<RealT>;
          component->evaluateAdjointIntegrand();
          yB[row] = ZERO<RealT>;

          for (size_t k = 0; k < fS.size(); ++k)
          {
            fS[k][row] -= gB[sensitivity_parameters_[k]];
          }
        }
      }
      return 0;
    }

    /**
     * @brief Evaluate dz^T H dz, where dz has the derivatives of y, yp and p, and
     * H is the Hessian of g - yB^T F in them
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateHessianIntegrand(const std::vector<const ScalarT*>& yS,
                                                                       const std::vector<const ScalarT*>& ypS,
                                                                       ScalarT*                           hB)
    {
      const size_t n      = static_cast<size_t>(size_);
      const size_t n_sens = yS.size();

      for (size_t k = 0; k < n_sens; ++k)
      {
        for (size_t i = 0; i < n; ++i)
        {
          dz_[i * n_sens + k]       = yS[k][i];
          dz_[(n + i) * n_sens + k] = ypS[k][i];
        }
        dz_[(2 * n + k) * n_sens + k] = ONE<RealT>;
      }

      std::fill(hdz_.begin(), hdz_.end(), ZERO<RealT>);
      const auto addProduct = [&](size_t row, size_t col, RealT value)
      {
        for (size_t k = 0; k < n_sens; ++k)
        {
          hdz_[row * n_sens + k] += value * dz_[col * n_sens + k];
        }
      };

      for (auto* component : all_components_)
      {
        component->evaluateAdjointHessian();
        const auto& entries = component->getAdjointHessian();
        for (size_t i = 0; i < entries.values.size(); ++i)
        {
          addProduct(entries.rows[i], entries.cols[i], -entries.values[i]);
        }
      }

      if (squared_objective_)
      {
        for (const auto* node : objective_)
        {
          addProduct(node->getVariableIndex(), node->getVariableIndex(), TWO<RealT>);
        }
      }

      std::fill_n(hB, n_sens * (n_sens + 1) / 2, ZERO<RealT>);
      for (size_t row = 0; row < 2 * n + n_sens; ++row)
      {
        const ScalarT* dz  = &dz_[row * n_sens];
        const ScalarT* hdz = &hdz_[row * n_sens];
        if (std::all_of(hdz, hdz + n_sens, [](ScalarT value)
                        { return value == ZERO<RealT>; }))
        {
          continue;
        }

        ScalarT* lower = hB;
        for (size_t j = 0; j < n_sens; ++j)
        {
          for (size_t k = 0; k <= j; ++k)
          {
            *lower++ += dz[j] * hdz[k];
          }
        }
      }
      return 0;
    }

    /**
     * @brief Update time
     *
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::updateTime(RealT t, RealT a)
    {
      time_  = t;
      alpha_ = a;
      for (const auto& component : components_)
      {
        component->updateTime(t, a);
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->updateTime(t, a);
      }
    }

    /**
     * @brief Add bus
     *
     * Add bus at the end of the bus array and map bus ID with GridKit's ID for the bus
     *
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addBus(BusT* bus)
    {
      IdxT gridkit_bus_id                = static_cast<IdxT>(buses_.size());
      gridkit_bus_indices_[bus->busID()] = gridkit_bus_id;
      buses_.push_back(bus);
      allocated_ = false;
    }

    /**
     * @brief Add component
     *
     * Add component at the end of the components array and set GridKit's component ID
     *
     * @param[in] component - Component to add
     * @param[in] label     - ComponentData::label() of the device (e.g. "Genrou_1"),
     *                        or empty for components without case-file data
     *
     * @pre This system has no subsystems.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addComponent(ComponentT* component, const std::string& label)
    {
      if (!subsystems_.empty())
      {
        Log::error() << "A system with subsystems cannot contain devices\n";
        throw std::runtime_error("SystemModel::addComponent failed");
      }

      IdxT gridkit_component_id = static_cast<IdxT>(components_.size());
      component->setGridKitComponentID(gridkit_component_id);
      component->setSystemBase(this->freq_system_base_,
                               this->va_system_base_);
      components_.push_back(component);
      component_labels_.push_back(label);
      if (!label.empty())
      {
        gridkit_component_indices_[label] = gridkit_component_id;
      }
      allocated_ = false;
    }

    /**
     * @brief Add subsystem; deleted with this system if it owns its components
     *
     * @pre The subsystem is not allocated and not part of another system, and
     * has the same system bases. This system has no devices.
     *
     * @note Repeated IDs are reported by verify().
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addSubsystem(SystemModel* subsystem)
    {
      if (subsystem == nullptr || subsystem == this || subsystem->is_subsystem_)
      {
        Log::error() << "Invalid subsystem or subsystem already in a system\n";
        throw std::runtime_error("SystemModel::addSubsystem failed");
      }

      if (!components_.empty())
      {
        Log::error() << "A system with devices cannot contain subsystems\n";
        throw std::runtime_error("SystemModel::addSubsystem failed");
      }

      if (subsystem->freq_system_base_ != this->freq_system_base_
          || subsystem->va_system_base_ != this->va_system_base_)
      {
        Log::error() << "Subsystem bases differ from the parent's\n";
        throw std::runtime_error("SystemModel::addSubsystem failed");
      }

      subsystem->is_subsystem_ = true;
      subsystem->setGridKitComponentID(static_cast<IdxT>(subsystems_.size()));
      subsystems_.push_back(subsystem);
      allocated_ = false;
    }

    /**
     * @brief Report every bus, signal, component or subsystem ID that repeats
     * in this system's tree
     *
     * One tree insert per ID, so the cost is N log N in the number of IDs.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::checkUniqueIds(Model::ConfigurationChecks& checks) const
    {
      std::set<IdxT>        bus_ids;
      std::set<IdxT>        signal_ids;
      std::set<std::string> labels;
      std::set<std::string> subsystem_ids;

      std::vector<const SystemModel*> systems{this};
      for (std::size_t entry = 0; entry < systems.size(); ++entry)
      {
        const SystemModel* system = systems[entry];

        if (!system->id_.empty() && !subsystem_ids.insert(system->id_).second)
        {
          checks.fail(std::format("Duplicate subsystem ID {}", system->id_));
        }

        // TODO: buses built in code share INVALID_INDEX, so they are not checked.
        for (const auto* bus : system->buses_)
        {
          if (bus->busID() != INVALID_INDEX<IdxT> && !bus_ids.insert(bus->busID()).second)
          {
            checks.fail(std::format("Duplicate bus ID {}", bus->busID()));
          }
        }

        for (const auto* node : system->signal_nodes_.nodes())
        {
          if (!signal_ids.insert(node->signalId()).second)
          {
            checks.fail(std::format("Duplicate signal ID {}", node->signalId()));
          }
        }

        for (const auto& label : system->component_labels_)
        {
          if (!label.empty() && !labels.insert(label).second)
          {
            checks.fail(std::format("Duplicate component {}", label));
          }
        }

        systems.insert(systems.end(), system->subsystems_.begin(), system->subsystems_.end());
      }
    }

    /**
     * @brief Set system bases and propagate them to existing components.
     *
     * @param[in] freq_system_base - System frequency base in Hz.
     * @param[in] va_system_base - System power base in VA.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSystemBase(
        RealT freq_system_base, RealT va_system_base)
    {
      ComponentT::setSystemBase(freq_system_base, va_system_base);

      for (auto* component : components_)
      {
        component->setSystemBase(freq_system_base, va_system_base);
      }

      for (auto* subsystem : subsystems_)
      {
        subsystem->setSystemBase(freq_system_base, va_system_base);
      }
    }

    /**
     * @brief Return pointer to a bus of this system, its subsystems, or an
     * external bus
     *
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::BusT*
    SystemModel<scalar_type, index_type>::getBus(IdxT bus_id)
    {
      BusT* bus = findBus(bus_id);
      if (bus == nullptr && external_buses_.contains(bus_id))
      {
        bus = external_buses_.at(bus_id);
      }
      if (bus == nullptr)
      {
        Log::error() << "Unknown bus " << bus_id << "\n";
        throw std::runtime_error("SystemModel bus lookup failed");
      }
      return bus;
    }

    /**
     * @brief Return pointer to a bus of this system or its subsystems, or
     * nullptr if there is none
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::BusT*
    SystemModel<scalar_type, index_type>::findBus(IdxT bus_id)
    {
      BusT*      bus = nullptr;
      const auto it  = gridkit_bus_indices_.find(bus_id);
      if (it != gridkit_bus_indices_.end())
      {
        bus = buses_[it->second];
        assert(bus->busID() == bus_id);
      }

      for (IdxT subsystem = 0; bus == nullptr && subsystem < numSubsystems(); ++subsystem)
      {
        bus = subsystems_[subsystem]->findBus(bus_id);
      }
      return bus;
    }

    /**
     * @brief Return the number of this system's own buses, without those of
     * its subsystems
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::numBuses() const
    {
      return static_cast<IdxT>(buses_.size());
    }

    /**
     * @brief Return the bus_id of one of this system's own buses
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::getBusId(IdxT gridkit_bus_id) const
    {
      return buses_.at(gridkit_bus_id)->busID();
    }

    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::numComponents() const
    {
      return static_cast<IdxT>(components_.size());
    }

    /**
     * @brief Return the label (device class and case-file ID) of a component of
     * this system, empty if it has none
     */
    template <typename scalar_type, typename index_type>
    const std::string&
    SystemModel<scalar_type, index_type>::getComponentLabel(IdxT gridkit_component_id) const
    {
      return component_labels_.at(gridkit_component_id);
    }

    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::numSubsystems() const
    {
      return static_cast<IdxT>(subsystems_.size());
    }

    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>*
    SystemModel<scalar_type, index_type>::getSubsystem(IdxT index)
    {
      return subsystems_.at(index);
    }

    /**
     * @brief Global index of this system's first variable and residual
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::offset() const
    {
      return offset_;
    }

    /**
     * @brief External buses of this subsystem, in construction order
     */
    template <typename scalar_type, typename index_type>
    const std::vector<typename SystemModel<scalar_type, index_type>::BusT*>&
    SystemModel<scalar_type, index_type>::getExternalBuses() const
    {
      return ordered_external_buses_;
    }

    /**
     * @brief Return pointer to a signal of this system or its subsystems
     *
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SignalNodeT*
    SystemModel<scalar_type, index_type>::getSignalNode(IdxT signal_id)
    {
      SignalNodeT* node = findSignalNode(signal_id);
      if (node == nullptr)
      {
        Log::error() << "Unknown signal " << signal_id << "\n";
        throw std::runtime_error("SystemModel signal lookup failed");
      }
      return node;
    }

    /**
     * @brief Return pointer to a signal of this system or its subsystems, or
     * nullptr if there is none
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SignalNodeT*
    SystemModel<scalar_type, index_type>::findSignalNode(IdxT signal_id)
    {
      SignalNodeT* node = signal_nodes_.find(signal_id);
      for (IdxT subsystem = 0; node == nullptr && subsystem < numSubsystems(); ++subsystem)
      {
        node = subsystems_[subsystem]->findSignalNode(signal_id);
      }
      return node;
    }

    /**
     * @brief Return pointer to a component
     *
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::ComponentT*
    SystemModel<scalar_type, index_type>::getComponent(IdxT gridkit_component_id)
    {
      // gridkit_component_id_ is set by System model and guaranteed to be unique
      return components_[gridkit_component_id];
    }

    /**
     * @brief Return pointer to a branch of this system or its subsystems by
     * case-file `id`
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::BranchT*
    SystemModel<scalar_type, index_type>::getBranch(const std::string& id)
    {
      BranchT* branch = dynamic_cast<BranchT*>(findComponent("Branch_" + id));
      if (branch == nullptr)
      {
        Log::error() << "Unknown branch " << id << "\n";
        throw std::runtime_error("SystemModel branch lookup failed");
      }
      return branch;
    }

    /**
     * @brief Return pointer to a component of this system or its subsystems by
     * label (device class and case-file ID, e.g. "Genrou_1")
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::ComponentT*
    SystemModel<scalar_type, index_type>::getComponent(const std::string& label)
    {
      ComponentT* component = findComponent(label);
      if (component == nullptr)
      {
        Log::error() << "Unknown component " << label << "\n";
        throw std::runtime_error("SystemModel component lookup failed");
      }
      return component;
    }

    /**
     * @brief Return pointer to a component of this system or its subsystems by
     * label, or nullptr if there is none
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::ComponentT*
    SystemModel<scalar_type, index_type>::findComponent(const std::string& label)
    {
      ComponentT* component = nullptr;
      const auto  it        = gridkit_component_indices_.find(label);
      if (it != gridkit_component_indices_.end())
      {
        component = components_[it->second];
      }

      for (IdxT subsystem = 0; component == nullptr && subsystem < numSubsystems(); ++subsystem)
      {
        component = subsystems_[subsystem]->findComponent(label);
      }
      return component;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
