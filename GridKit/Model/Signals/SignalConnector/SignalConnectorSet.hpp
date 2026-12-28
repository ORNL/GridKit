/**
 * @file SignalConnectorSet.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Collection of signal connectors.
 */

#pragma once

#include <cassert>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorData.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Signals
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Manage a collection of signal connectors specified for a system model
     *
     * This class manages the memory and access of signal connectors for a
     * SystemModel. A SignalConnector can be accessed either by id or name.
     */
    template <typename scalar_type, typename index_type>
    class SignalConnectorSet
    {
    public:
      using ScalarT              = scalar_type;
      using IdxT                 = index_type;
      using SignalConnectorT     = SignalConnector<ScalarT, IdxT>;
      using RealT                = typename SignalConnectorT::RealT;
      using SignalConnectorDataT = SignalConnectorData<RealT, IdxT>;

      SignalConnectorSet()                                     = default;
      SignalConnectorSet(const SignalConnectorSet&)            = delete;
      SignalConnectorSet& operator=(const SignalConnectorSet&) = delete;

      ~SignalConnectorSet()
      {
        for (auto node : signal_connectors_)
        {
          delete node;
        }
      }

      /**
       * @brief Create a new node based on the input data
       */
      void add(const SignalConnectorDataT& node_data)
      {
        auto node = new SignalConnectorT(node_data);
        signal_connectors_.push_back(node);
        signal_connector_id_map_[node_data.signal_id] = node;
        signal_connector_name_map_[node_data.name]    = node;
      }

      /**
       * @brief Access a SignalConnector using its id
       *
       * @throws std::runtime_error if no node has this ID
       */
      SignalConnectorT* operator[](IdxT signal_id)
      {
        if (!signal_connector_id_map_.contains(signal_id))
        {
          Log::error() << "Unknown signal ID " << signal_id << "\n";
          throw std::runtime_error("SignalConnectorSet lookup failed");
        }

        auto* node = signal_connector_id_map_.at(signal_id);
        assert(node->signalId() == signal_id);
        return node;
      }

      /**
       * @brief Return the SignalConnector with this id, or nullptr if there is none
       */
      SignalConnectorT* find(IdxT signal_id) const
      {
        SignalConnectorT* node = nullptr;
        const auto        it   = signal_connector_id_map_.find(signal_id);
        if (it != signal_connector_id_map_.end())
        {
          node = it->second;
        }
        return node;
      }

      /**
       * @brief Access a SignalConnector using its name
       */
      SignalConnectorT* operator[](const std::string& signal_name)
      {
        return signal_connector_name_map_.at(signal_name);
      }

      /**
       * @brief Signal connectors in the order they were added
       */
      const std::vector<SignalConnectorT*>& nodes() const
      {
        return signal_connectors_;
      }

    private:
      /// Vector of nodes
      std::vector<SignalConnectorT*>                     signal_connectors_;
      /// Map of ids to nodes
      std::unordered_map<IdxT, SignalConnectorT*>        signal_connector_id_map_;
      /// Map of names to nodes
      std::unordered_map<std::string, SignalConnectorT*> signal_connector_name_map_;
    };
  } // namespace Signals
} // namespace GridKit
