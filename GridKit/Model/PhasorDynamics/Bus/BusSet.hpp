/**
 * @file BusSet.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Collection of buses.
 */

#pragma once

#include <stdexcept>
#include <unordered_map>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Buses a component can connect to, accessed by bus ID
     *
     * This class does not own the buses.
     */
    template <typename scalar_type, typename index_type>
    class BusSet
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using BusT    = BusBase<ScalarT, IdxT>;

      /**
       * @brief Add a bus; a repeated ID replaces the earlier bus
       */
      void add(BusT* bus)
      {
        bus_id_map_[bus->busID()] = bus;
      }

      /**
       * @brief Access a bus using its ID
       *
       * @throws std::runtime_error if no bus has this ID
       */
      BusT* operator[](IdxT bus_id)
      {
        BusT* bus = find(bus_id);
        if (bus == nullptr)
        {
          Log::error() << "Unknown bus " << bus_id << "\n";
          throw std::runtime_error("BusSet lookup failed");
        }
        return bus;
      }

      /**
       * @brief Return the bus with this ID, or nullptr if there is none
       */
      BusT* find(IdxT bus_id) const
      {
        BusT*      bus = nullptr;
        const auto it  = bus_id_map_.find(bus_id);
        if (it != bus_id_map_.end())
        {
          bus = it->second;
        }
        return bus;
      }

    private:
      /// Map of IDs to buses
      std::unordered_map<IdxT, BusT*> bus_id_map_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
