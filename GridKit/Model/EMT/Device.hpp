/**
 * @file Device.hpp
 * @brief Port mapping and equation evaluation for EMT devices.
 */

#pragma once

#include <algorithm>
#include <optional>
#include <span>
#include <string_view>

#include <GridKit/Model/EMT/BusPorts.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief A device declares the local blocks it reads and contributes.
     *
     * Outputs refer to internal variables. Once all devices have linked
     * their outputs, inputs can be mapped in any device order.
     * @tparam scalar_type Scalar used to evaluate the device.
     * @tparam index_type Index into the system vectors.
     * @tparam model_type Device implementing the residual kernels.
     * @tparam data_type Device data declaring the port names.
     */
    template <typename scalar_type,
              typename index_type,
              template <typename, typename> typename model_type,
              template <typename, typename> typename data_type>
    class Device : public Component<scalar_type, index_type>
    {
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using ModelT       = model_type<ScalarT, IdxT>;
      using ComponentT   = Component<ScalarT, IdxT>;
      using RealT        = typename ComponentT::RealT;
      using SignalBlockT = typename ComponentT::SignalBlock;

    public:
      using ModelDataT = data_type<RealT, IdxT>;

      auto& getBusPorts()
      {
        return bus_ports_;
      }

      auto& getPorts()
      {
        return ports_;
      }

      const auto& getPorts() const
      {
        return ports_;
      }

      /// Link each connected output to the source variables and their indices.
      int allocate() override
      {
        if (const int status = ComponentT::allocate())
        {
          return status;
        }
        for (const auto key : Utilities::enum_values<typename ModelDataT::SignalOutputs>())
        {
          const auto& block = outputs_[key];
          if (!fits(block.offset, block.size, this->size_))
          {
            Log::error() << "Invalid output block for " << Utilities::enum_name(key) << '\n';
            return -1;
          }
          if (auto& output = ports_.out[key])
          {
            output.link(this->y_.getData() + block.offset,
                        this->y_indices_.getData() + block.offset,
                        block.size);
          }
        }
        return 0;
      }

      /**
       * @brief Locate a writable signal input in the system input vector.
       * @param[in] name Input name from the manifest.
       * @pre The component has been bound to the system and its ports mapped.
       * @return Offset and width, or no block for a connected or unknown input.
       */
      std::optional<SignalBlockT> openInput(std::string_view name) const override
      {
        const auto key = Utilities::enum_cast<typename ModelDataT::SignalInputs>(name);
        if (!key || ports_.in[*key].connected())
        {
          return std::nullopt;
        }
        auto block    = inputs_[*key];
        block.offset += this->input_offset_;
        return block;
      }

      /**
       * @brief Map terminal reads, injections and connected signals.
       * @pre All buses are bound and all signal sources have linked their outputs.
       * @return 0 on success, negative for a malformed block.
       */
      int setIndices() override
      {
        auto* w = this->w_indices_.getData();
        auto* h = this->h_indices_.getData();
        for (const auto key : Utilities::enum_values<typename ModelDataT::Buses>())
        {
          const auto& bus   = bus_ports_[key];
          const auto& block = buses_[key];
          if (!block.active)
          {
            if (bus.connected())
            {
              Log::error() << "Unexpected bus at " << Utilities::enum_name(key) << '\n';
              return -1;
            }
            continue;
          }
          const auto phases = block.phases;
          const IdxT n      = bus.size(phases);
          if ((!block.voltage && !block.derivative && !block.current)
              || (block.voltage && !fits(*block.voltage, n, this->w_size_))
              || (block.derivative && !fits(*block.derivative, n, this->w_size_))
              || (block.current && !fits(*block.current, n, this->h_size_)))
          {
            Log::error() << "Invalid bus block for " << Utilities::enum_name(key) << '\n';
            return -1;
          }
          if (block.voltage)
          {
            bus.setVoltageIndices(w + *block.voltage, phases);
          }
          if (block.derivative)
          {
            bus.setVoltageIndices(w + *block.derivative, phases);
            const auto first = static_cast<std::ptrdiff_t>(*block.derivative);
            std::fill_n(this->w_tag_.begin() + first, n, true);
          }
          if (block.current)
          {
            bus.setResidualIndices(h + *block.current, phases);
          }
        }
        for (const auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& [offset, size, current] = inputs_[key];
          if (!fits(offset, size, this->w_size_) || (current && !fits(*current, size, this->size_)))
          {
            Log::error() << "Invalid input block for " << Utilities::enum_name(key) << '\n';
            return -1;
          }
          if (const auto& input = ports_.in[key])
          {
            std::ranges::copy(input.signalVariableIndices(size), w + offset);
          }
        }
        this->w_indices_.setDataUpdated();
        this->h_indices_.setDataUpdated();
        return 0;
      }

      /// Return the first failure from the internal or coupling equations.
      int evaluateResidual() override
      {
        const int status = this->evaluateKernels(static_cast<const ModelT&>(*this),
                                                 this->y_.getData(),
                                                 this->yp_.getData(),
                                                 this->w_.getData(),
                                                 this->f_.getData(),
                                                 this->h_.getData());
        this->f_.setDataUpdated();
        this->h_.setDataUpdated();
        return status;
      }

    protected:
      struct BusBlock
      {
        std::optional<IdxT>   voltage{};    ///< First voltage in w
        std::optional<IdxT>   derivative{}; ///< First voltage derivative in w
        std::optional<IdxT>   current{};    ///< First injection in h
        std::span<const IdxT> phases{};     ///< Model-owned local phase map, from 1
        bool                  active{true}; ///< Inactive terminals must be disconnected
      };

      BusPorts<ScalarT, IdxT, ModelDataT>                                  bus_ports_;
      Utilities::EnumMap<typename ModelDataT::Buses, BusBlock>             buses_;
      Utilities::EnumMap<typename ModelDataT::SignalInputs, SignalBlockT>  inputs_;
      Utilities::EnumMap<typename ModelDataT::SignalOutputs, SignalBlockT> outputs_;

    private:
      static bool fits(IdxT offset, IdxT size, IdxT limit)
      {
        return size > 0 && offset <= limit && size <= limit - offset;
      }

      Signals::SignalPorts<ScalarT, ModelDataT> ports_;
    };
  } // namespace EMT
} // namespace GridKit
