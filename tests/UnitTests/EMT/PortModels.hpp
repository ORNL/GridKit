/**
 * @file PortModels.hpp
 * @brief Small devices for testing independent bus and signal connections.
 */

#pragma once

#include <array>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Device.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Utilities::EmptyEnum;

    enum class Terminals : size_t
    {
      sense,
      inject,
    };

    template <typename real_type, typename index_type>
    using TransconductanceData =
        EMT::ComponentData<real_type,
                           index_type,
                           EmptyEnum,
                           Terminals,
                           EmptyEnum,
                           EmptyEnum,
                           EmptyEnum,
                           EmptyEnum>;

    /// Read two voltages and inject three currents without internal variables.
    template <typename scalar_type, typename index_type>
    class Transconductance final
      : public EMT::Device<scalar_type, index_type, Transconductance, TransconductanceData>
    {
      static constexpr std::array<index_type, 3> PHASES{2, 1, 2};

    public:
      static constexpr Model::ComponentManifest<EmptyEnum,
                                                Terminals,
                                                EmptyEnum,
                                                EmptyEnum,
                                                EmptyEnum,
                                                EmptyEnum>
          MANIFEST{
              .class_name  = "Transconductance",
              .description = "Voltage-controlled current source",
              .buses       = {{{Terminals::sense, "Measured voltages"},
                               {Terminals::inject, "Current injections"}}},
          };

      explicit Transconductance(const TransconductanceData<scalar_type, index_type>&)
      {
        this->w_size_                   = 2;
        this->h_size_                   = PHASES.size();
        this->buses_[Terminals::sense]  = {.voltage = 0};
        this->buses_[Terminals::inject] = {.current = 0, .phases = PHASES};
      }

      Model::ConfigurationChecks verify() const override
      {
        Model::ConfigurationChecks checks;
        this->bus_ports_.verify(checks, {2, 2});
        return checks;
      }

      int initialize() override
      {
        return 0;
      }

      int evaluateJacobian() override
      {
        const int status = this->evaluatePartials(*this);
        return status == 0 ? this->constructCoo() : status;
      }

      template <typename value_type>
      int evaluateInternalResidual(const value_type*,
                                   const value_type*,
                                   const value_type*,
                                   value_type*) const
      {
        return 0;
      }

      // Deliberately change one dependency without changing the entry count.
      bool change_column{false};

      template <typename value_type>
      int evaluateCouplingResidual(const value_type*,
                                   const value_type*,
                                   const value_type* w,
                                   value_type*       h) const
      {
        h[0] = w[0];
        h[1] = w[change_column ? 0 : 1];
        h[2] = w[0];
        return 0;
      }
    };

    enum class Input : size_t
    {
      u,
    };

    template <typename real_type, typename index_type>
    using FollowerData =
        EMT::ComponentData<real_type,
                           index_type,
                           EmptyEnum,
                           EmptyEnum,
                           Input,
                           EmptyEnum,
                           EmptyEnum,
                           Input>;

    /// A signal-only device with no coupling kernel.
    template <typename scalar_type, typename index_type>
    class Follower final : public EMT::Device<scalar_type, index_type, Follower, FollowerData>
    {
    public:
      static constexpr Model::ComponentManifest<EmptyEnum,
                                                EmptyEnum,
                                                Input,
                                                EmptyEnum,
                                                EmptyEnum,
                                                Input>
          MANIFEST{
              .class_name     = "Follower",
              .description    = "Signal follower",
              .inputs         = {{{Input::u, "Command"}}},
              .initial_values = {{{Input::u, "-", "Command"}}},
          };

      explicit Follower(const FollowerData<scalar_type, index_type>& data)
        : u_(EMT::requireInitialValue(data, Input::u, 1))
      {
        this->size_             = 1;
        this->w_size_           = 1;
        this->inputs_[Input::u] = {0, 1};
      }

      Model::ConfigurationChecks verify() const override
      {
        return {};
      }

      int initialize() override
      {
        if (!this->getPorts().in[Input::u].connected())
        {
          this->w_.getData()[0] = u_.values[0][0];
          this->w_.setDataUpdated();
        }
        return this->initializeVariables(0, 1, u_);
      }

      int evaluateJacobian() override
      {
        const int status = this->evaluatePartials(*this);
        return status == 0 ? this->constructCoo() : status;
      }

      template <typename value_type>
      int evaluateInternalResidual(const value_type* y,
                                   const value_type*,
                                   const value_type* w,
                                   value_type*       f) const
      {
        f[0] = w[0] - y[0];
        return 0;
      }

    private:
      EMT::InitialValue<scalar_type> u_;
    };
  } // namespace Testing
} // namespace GridKit
