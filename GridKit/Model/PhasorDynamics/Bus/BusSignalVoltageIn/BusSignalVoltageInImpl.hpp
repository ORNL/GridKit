/**
 * @file BusSignalVoltageInImpl.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Implementation of a bus whose voltage is set by input signals.
 */

#include <cmath>
#include <format>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /*!
     * @brief Constructor for a bus whose voltage is set by input signals.
     *
     * - Number of equations = 0 (size_)
     * - Number of variables = 0 (size_)
     */
    template <typename scalar_type, typename index_type>
    BusSignalVoltageIn<scalar_type, index_type>::BusSignalVoltageIn()
    {
      size_ = 0;
    }

    /*!
     * @brief Constructor with the signature of other buses.
     *
     * The voltage arguments are ignored; this bus reads its voltage from
     * its input signals only.
     */
    template <typename scalar_type, typename index_type>
    BusSignalVoltageIn<scalar_type, index_type>::BusSignalVoltageIn(ScalarT /* Vr */, ScalarT /* Vi */)
    {
      size_ = 0;
    }

    /**
     * @brief Construct a new BusSignalVoltageIn from bus data.
     *
     * The initial voltage in `data` is ignored; this bus reads its voltage
     * from its input signals only.
     *
     * @param[in] data - structure with bus data
     */
    template <typename scalar_type, typename index_type>
    BusSignalVoltageIn<scalar_type, index_type>::BusSignalVoltageIn(const ModelDataT& data)
    {
      bus_id_        = data.bus_id;
      size_          = 0;
      monitor_       = std::make_unique<MonitorT>("Bus", data.name, data.monitored_variables);
      using Variable = typename ModelDataT::MonitorableVariables;
      monitor_->set(Variable::Vr, [this]
                    { return this->getVoltage().first; });
      monitor_->set(Variable::Vi, [this]
                    { return this->getVoltage().second; });
      monitor_->set(Variable::Vm, [this]
                    {
                      const auto [vr, vi] = this->getVoltage();
                      return std::sqrt(vr * vr + vi * vi); });
      monitor_->set(Variable::Va, [this]
                    {
                      const auto [vr, vi] = this->getVoltage();
                      return std::atan2(vi, vr); });
    }

    template <typename scalar_type, typename index_type>
    BusSignalVoltageIn<scalar_type, index_type>::~BusSignalVoltageIn()
    {
      if (coo_jac_ != nullptr)
      {
        delete coo_jac_;
        coo_jac_ = nullptr;
      }
    }

    /*!
     * @brief Allocate (empty) bus storage and link output signals.
     *
     * Signal outlets `ir` and `ii` are linked to the current sums here, so
     * they have to be connected before this method is called. The current
     * sums are not system variables, so the linked indices are invalid.
     */
    template <typename scalar_type, typename index_type>
    int BusSignalVoltageIn<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();

      h_[0] = 0.0;
      h_[1] = 0.0;

      if (auto ir_port = ports_.out.template get<BusSignalOutputs::ir>())
      {
        ir_port.link(&h_[0], &ir_index_);
      }
      if (auto ii_port = ports_.out.template get<BusSignalOutputs::ii>())
      {
        ii_port.link(&h_[1], &ii_index_);
      }
      return 0;
    }

    /**
     * @brief Check that the voltage inlets are connected and linked, and
     * that connected outlets are linked.
     *
     * Both voltage inlets `vr` and `vi` are mandatory, since the bus has no
     * voltage of its own and no default value is allowed.
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks BusSignalVoltageIn<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("BusSignalVoltageIn");

      auto check_input = [&]<BusSignalInputs input>(const char* name)
      {
        const auto& port = ports_.in.template get<input>();
        if (!port.connected())
        {
          checks.fail(std::format("{} signal inlet is not connected; a default voltage is not allowed", name));
        }
        else if (!port.linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      auto check_output = [&]<BusSignalOutputs output>(const char* name)
      {
        const auto& port = ports_.out.template get<output>();
        if (port.connected() && !port.linked())
        {
          checks.fail(std::format("{} signal attached but not linked; connect signal ports before allocate()", name));
        }
      };

      check_input.template  operator()<BusSignalInputs::vr>("Vr");
      check_input.template  operator()<BusSignalInputs::vi>("Vi");
      check_output.template operator()<BusSignalOutputs::ir>("Ir");
      check_output.template operator()<BusSignalOutputs::ii>("Ii");

      return checks;
    }

    /**
     * @brief Set the bus ID
     */
    template <typename scalar_type, typename index_type>
    int BusSignalVoltageIn<scalar_type, index_type>::setBusID(IdxT bus_id)
    {
      bus_id_ = bus_id;
      return 0;
    }

    /**
     * @brief No variables to tag.
     */
    template <typename scalar_type, typename index_type>
    int BusSignalVoltageIn<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    /**
     * @brief No variables, nothing to set.
     */
    template <typename scalar_type, typename index_type>
    int BusSignalVoltageIn<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    /*!
     * @brief Reset current sums. The voltage is owned by the signal sources.
     */
    template <typename scalar_type, typename index_type>
    int BusSignalVoltageIn<scalar_type, index_type>::initialize()
    {
      h_[0] = 0.0;
      h_[1] = 0.0;
      return 0;
    }

    /// This bus has no local equations.
    template <typename scalar_type, typename index_type>
    int BusSignalVoltageIn<scalar_type, index_type>::evaluateResidual()
    {
      return 0;
    }

    /**
     * @brief There is no Jacobian for a bus without variables.
     *
     * @return int - error code
     */
    template <typename scalar_type, typename index_type>
    int BusSignalVoltageIn<scalar_type, index_type>::evaluateJacobian()
    {
      if (coo_jac_ == nullptr)
      {
        nnz_     = 0;
        coo_jac_ = new CooMatrixT(0, 0, 0);
      }
      return 0;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
