/**
 * @file PartitionPlacement.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 * @brief Place the contents of flat system model data in the partitions of a partition file.
 */
#include "PartitionPlacement.hpp"

#include <format>
#include <stdexcept>

#include <GridKit/Constants.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    template <typename real_type, typename index_type>
    SystemModelData<real_type, index_type> PartitionPlacement<real_type, index_type>::apply(
        const DataT&          data,
        const PartitionDataT& partition)
    {
      if (!data.subsystems.empty())
      {
        Log::error() << "A partition file can only be applied to a flat case\n";
        throw std::runtime_error("PartitionPlacement::apply failed");
      }

      PartitionPlacement placement(data);
      return placement.place(partition);
    }

    /**
     * Records the buses and signal groups of the devices. They do not depend
     * on the partition.
     */
    template <typename real_type, typename index_type>
    PartitionPlacement<real_type, index_type>::PartitionPlacement(const DataT& data)
      : data_(data),
        checks_("Partition file")
    {
      // Buses and their signals
      for (IdxT bus = 0; bus < data_.bus.size(); ++bus)
      {
        const auto& bus_data = data_.bus[bus];
        bus_index_.emplace(bus_data.bus_id, bus);
        for (const auto& port : bus_data.signal_inputs)
        {
          signal_bus_[port.second] = bus;
        }
        for (const auto& port : bus_data.signal_outputs)
        {
          signal_bus_[port.second] = bus;
        }
      }
      bus_internal_leaf_.assign(data_.bus.size(), INVALID_INDEX<IdxT>);
      bus_last_leaf_.assign(data_.bus.size(), INVALID_INDEX<IdxT>);

      addAllDevices();

      // Label each device with the lowest device index of its signal group.
      const IdxT num_devices = device_labels_.size();
      device_group_.resize(num_devices);

      // Each device starts as its own group
      for (IdxT device = 0; device < num_devices; ++device)
      {
        device_group_[device] = device;
      }

      // Signals chain devices together, so labels are passed along until none
      // changes.
      bool changed = true;
      while (changed)
      {
        changed = false;
        for (IdxT use = 0; use < signal_use_id_.size(); ++use)
        {
          const IdxT device    = signal_use_device_[use];
          const IdxT signal_id = signal_use_id_[use];
          signal_group_.emplace(signal_id, device_group_[device]);
          const IdxT group = signal_group_.at(signal_id);
          if (group < device_group_[device])
          {
            device_group_[device] = group;
            changed               = true;
          }
          else if (device_group_[device] < group)
          {
            signal_group_[signal_id] = device_group_[device];
            changed                  = true;
          }
        }
      }

      group_leaf_.assign(num_devices, INVALID_INDEX<IdxT>);
    }

    /**
     * @brief Add the devices of all types, in the order of fillSystem().
     *
     * Devices are numbered in this order.
     */
    template <typename real_type, typename index_type>
    void PartitionPlacement<real_type, index_type>::addAllDevices()
    {
      addDevices(data_.branch);
      addDevices(data_.regca);
      addDevices(data_.cbest);
      addDevices(data_.cimtr3);
      addDevices(data_.cstatt);
      addDevices(data_.csvgn1);
      addDevices(data_.pv1g);
      addDevices(data_.pvd1);
      addDevices(data_.regcc);
      addDevices(data_.regfma1);
      addDevices(data_.regfmb1);
      addDevices(data_.svcwsc);
      addDevices(data_.wt2g1);
      addDevices(data_.wt3g1);
      addDevices(data_.wt4g1);
      addDevices(data_.reecb);
      addDevices(data_.wtgta);
      addDevices(data_.wtgara);
      addDevices(data_.wtgtrqa);
      addDevices(data_.wtgpta);
      addDevices(data_.wt2e1);
      addDevices(data_.wt12t1);
      addDevices(data_.wt12a1);
      addDevices(data_.wt3e1);
      addDevices(data_.wt3t1);
      addDevices(data_.wt3p1);
      addDevices(data_.pv1e);
      addDevices(data_.reecc);
      addDevices(data_.wt4e1);
      addDevices(data_.repca);
      addDevices(data_.lcfb1);
      addDevices(data_.var2);
      addDevices(data_.genrou);
      addDevices(data_.gensal);
      addDevices(data_.genclassical);
      addDevices(data_.genpwfluxdecay);
      addDevices(data_.genpwtwoaxis);
      addDevices(data_.genqec);
      addDevices(data_.genroe);
      addDevices(data_.gensae);
      addDevices(data_.gentpf);
      addDevices(data_.gentpj);
      addDevices(data_.gentra);
      addDevices(data_.loadz);
      addDevices(data_.loadzip);
      addDevices(data_.cim5);
      addDevices(data_.dlight);
      addDevices(data_.extl);
      addDevices(data_.ieel);
      addDevices(data_.ldfr);
      addDevices(data_.wscc);
      addDevices(data_.gov);
      addDevices(data_.esdc1a);
      addDevices(data_.gastpti);
      addDevices(data_.hygov);
      addDevices(data_.gastge);
      addDevices(data_.gpwscc);
      addDevices(data_.hyg3);
      addDevices(data_.hygovr);
      addDevices(data_.ieeeg3);
      addDevices(data_.ieesgo);
      addDevices(data_.isogov1);
      addDevices(data_.pidgov);
      addDevices(data_.turczt);
      addDevices(data_.ucbgt);
      addDevices(data_.urgs3t);
      addDevices(data_.w2301);
      addDevices(data_.wehgov);
      addDevices(data_.wpidhy);
      addDevices(data_.wshydd);
      addDevices(data_.wsieg1);
      addDevices(data_.exciter);
      addDevices(data_.sexspti);
      addDevices(data_.emac1t);
      addDevices(data_.esac1a);
      addDevices(data_.esac2a);
      addDevices(data_.esac3a);
      addDevices(data_.esac4a);
      addDevices(data_.esac5a);
      addDevices(data_.esac7b);
      addDevices(data_.esac8b);
      addDevices(data_.esdc3a);
      addDevices(data_.esdc4b);
      addDevices(data_.esst1a);
      addDevices(data_.esst2a);
      addDevices(data_.esst3a);
      addDevices(data_.esst5b);
      addDevices(data_.esst6b);
      addDevices(data_.esst7b);
      addDevices(data_.ex2000);
      addDevices(data_.exbas);
      addDevices(data_.exbbc);
      addDevices(data_.exeli);
      addDevices(data_.exst2);
      addDevices(data_.exst3);
      addDevices(data_.ieeet3);
      addDevices(data_.ivoex);
      addDevices(data_.rexs);
      addDevices(data_.texs);
      addDevices(data_.urst5t);
      addDevices(data_.stabilizer);
      addDevices(data_.iee2st);
      addDevices(data_.maxex2);
      addDevices(data_.mnlex1);
      addDevices(data_.oel3c);
      addDevices(data_.pss2a);
      addDevices(data_.pss3b);
      addDevices(data_.pss4b);
      addDevices(data_.pss5c);
      addDevices(data_.psssh);
      addDevices(data_.st2cut);
      addDevices(data_.stab2a);
      addDevices(data_.stab4);
      addDevices(data_.stbsvc);
      addDevices(data_.uel1);
      addDevices(data_.uel2);
      addDevices(data_.constant_source);
      addDevices(data_.function_source);
    }

    /**
     * @brief Record the label, buses and signals of each device
     *
     * Buses are stored as case bus indices. Each signal port of a device
     * appends one entry to `signal_use_device_` (the device index) and
     * `signal_use_id_` (the signal ID).
     *
     * @todo Place devices using a bus signal in the leaf where the bus is internal.
     */
    template <typename real_type, typename index_type>
    template <class DeviceDataT>
    void PartitionPlacement<real_type, index_type>::addDevices(
        const std::vector<DeviceDataT>& devices)
    {
      for (const auto& device_data : devices)
      {
        const IdxT device = device_labels_.size();
        device_labels_.push_back(device_data.label());
        device_buses_.emplace_back();

        // Case bus indices of the device's buses
        for (const auto& port : device_data.buses)
        {
          checks_.check(bus_index_.contains(port.second),
                        std::format("device {} uses unknown bus {}",
                                    device_data.label(),
                                    port.second));
          if (bus_index_.contains(port.second))
          {
            device_buses_[device].push_back(bus_index_.at(port.second));
          }
        }

        // A signal of a bus stays in the bus's system, and subsystems do not
        // see their parent's signals. Devices using one are rejected for now.
        for (const auto& port : device_data.signal_inputs)
        {
          signal_use_device_.push_back(device);
          signal_use_id_.push_back(port.second);
          checks_.check(!signal_bus_.contains(port.second),
                        std::format("device {} uses signal {} of a bus",
                                    device_data.label(),
                                    port.second));
        }
        for (const auto& port : device_data.signal_outputs)
        {
          signal_use_device_.push_back(device);
          signal_use_id_.push_back(port.second);
          checks_.check(!signal_bus_.contains(port.second),
                        std::format("device {} uses signal {} of a bus",
                                    device_data.label(),
                                    port.second));
        }
      }
    }

    /**
     * @brief Build the system tree of `partition`, check the placement and fill the systems
     *
     * Every case bus must be listed and every signal group placed in a leaf.
     *
     * @throws std::runtime_error for a badly formed partition
     */
    template <typename real_type, typename index_type>
    SystemModelData<real_type, index_type> PartitionPlacement<real_type, index_type>::place(
        const PartitionDataT& partition)
    {
      // Copy, then clear the buses, signals and devices. Case metadata and
      // monitor sinks stay in the top system.
      DataT top = data_;
      top.bus.clear();
      top.signal.clear();
      top.branch.clear();
      top.regca.clear();
      top.cbest.clear();
      top.cimtr3.clear();
      top.cstatt.clear();
      top.csvgn1.clear();
      top.pv1g.clear();
      top.pvd1.clear();
      top.regcc.clear();
      top.regfma1.clear();
      top.regfmb1.clear();
      top.svcwsc.clear();
      top.wt2g1.clear();
      top.wt3g1.clear();
      top.wt4g1.clear();
      top.reecb.clear();
      top.wtgta.clear();
      top.wtgara.clear();
      top.wtgtrqa.clear();
      top.wtgpta.clear();
      top.wt2e1.clear();
      top.wt12t1.clear();
      top.wt12a1.clear();
      top.wt3e1.clear();
      top.wt3t1.clear();
      top.wt3p1.clear();
      top.pv1e.clear();
      top.reecc.clear();
      top.wt4e1.clear();
      top.repca.clear();
      top.lcfb1.clear();
      top.var2.clear();
      top.genrou.clear();
      top.gensal.clear();
      top.genclassical.clear();
      top.genpwfluxdecay.clear();
      top.genpwtwoaxis.clear();
      top.genqec.clear();
      top.genroe.clear();
      top.gensae.clear();
      top.gentpf.clear();
      top.gentpj.clear();
      top.gentra.clear();
      top.loadz.clear();
      top.loadzip.clear();
      top.cim5.clear();
      top.dlight.clear();
      top.extl.clear();
      top.ieel.clear();
      top.ldfr.clear();
      top.wscc.clear();
      top.gov.clear();
      top.esdc1a.clear();
      top.gastpti.clear();
      top.hygov.clear();
      top.gastge.clear();
      top.gpwscc.clear();
      top.hyg3.clear();
      top.hygovr.clear();
      top.ieeeg3.clear();
      top.ieesgo.clear();
      top.isogov1.clear();
      top.pidgov.clear();
      top.turczt.clear();
      top.ucbgt.clear();
      top.urgs3t.clear();
      top.w2301.clear();
      top.wehgov.clear();
      top.wpidhy.clear();
      top.wshydd.clear();
      top.wsieg1.clear();
      top.exciter.clear();
      top.sexspti.clear();
      top.emac1t.clear();
      top.esac1a.clear();
      top.esac2a.clear();
      top.esac3a.clear();
      top.esac4a.clear();
      top.esac5a.clear();
      top.esac7b.clear();
      top.esac8b.clear();
      top.esdc3a.clear();
      top.esdc4b.clear();
      top.esst1a.clear();
      top.esst2a.clear();
      top.esst3a.clear();
      top.esst5b.clear();
      top.esst6b.clear();
      top.esst7b.clear();
      top.ex2000.clear();
      top.exbas.clear();
      top.exbbc.clear();
      top.exeli.clear();
      top.exst2.clear();
      top.exst3.clear();
      top.ieeet3.clear();
      top.ivoex.clear();
      top.rexs.clear();
      top.texs.clear();
      top.urst5t.clear();
      top.stabilizer.clear();
      top.iee2st.clear();
      top.maxex2.clear();
      top.mnlex1.clear();
      top.oel3c.clear();
      top.pss2a.clear();
      top.pss3b.clear();
      top.pss4b.clear();
      top.pss5c.clear();
      top.psssh.clear();
      top.st2cut.clear();
      top.stab2a.clear();
      top.stab4.clear();
      top.stbsvc.clear();
      top.uel1.clear();
      top.uel2.clear();
      top.constant_source.clear();
      top.function_source.clear();

      buildSystem(partition, top);

      // Every case bus must be listed. A repeated case bus is never listed, so
      // it is reported here too.
      for (IdxT bus = 0; bus < data_.bus.size(); ++bus)
      {
        checks_.check(bus_last_leaf_[bus] != INVALID_INDEX<IdxT>,
                      std::format("bus {} is missing", data_.bus[bus].bus_id));
      }

      // Every signal group must be placed in a leaf
      for (IdxT device = 0; device < device_group_.size(); ++device)
      {
        if (device_group_[device] == device)
        {
          checks_.check(group_leaf_[device] != INVALID_INDEX<IdxT>,
                        std::format("no partition holds all buses of device {} and the devices"
                                    " connected to it by signals, or they have no bus",
                                    device_labels_[device]));
        }
      }

      if (!checks_.passed())
      {
        for (const auto& error : checks_.errors())
        {
          Log::error() << error << "\n";
        }
        throw std::runtime_error("PartitionPlacement::apply failed");
      }

      // A signal goes with its bus, or else with the devices using it.
      // Unused signals stay in the top system.
      signal_leaf_.assign(data_.signal.size(), INVALID_INDEX<IdxT>);
      for (IdxT signal = 0; signal < data_.signal.size(); ++signal)
      {
        const IdxT signal_id = data_.signal[signal].signal_id;
        if (signal_bus_.contains(signal_id))
        {
          const IdxT bus       = signal_bus_.at(signal_id);
          signal_leaf_[signal] = bus_internal_leaf_[bus];
        }
        else if (signal_group_.contains(signal_id))
        {
          const IdxT group     = signal_group_.at(signal_id);
          signal_leaf_[signal] = group_leaf_[group];
        }
      }

      // Leaves before the top system, so a root leaf lists its own buses first
      for (IdxT leaf = 0; leaf < leaf_systems_.size(); ++leaf)
      {
        DataT& system = *leaf_systems_[leaf];
        fillSystem(leaf, system);
      }
      fillSystem(INVALID_INDEX<IdxT>, top);

      return top;
    }

    /**
     * @brief Build the subsystems of `partition`, or record its bus lists if it is a leaf
     *
     * Leaves are numbered in file order, so each signal group goes to the
     * first leaf listing all its buses.
     */
    template <typename real_type, typename index_type>
    void PartitionPlacement<real_type, index_type>::buildSystem(const PartitionDataT& partition,
                                                                DataT&                system)
    {
      if (!partition.partitions.empty())
      {
        // A system with subsystems cannot hold devices on its own buses.
        checks_.check(partition.internal.empty() && partition.external.empty(),
                      std::format("{} has child partitions and bus lists, which is not supported",
                                  partition.name));

        // Subsystem IDs extend the parent ID, as in "0", "1", then "0.0", "0.1"
        std::string prefix;
        if (system.level != 0)
        {
          prefix = system.id + ".";
        }

        // The subsystem vector is not resized afterwards, so leaf_systems_
        // pointers into it stay valid.
        system.subsystems.resize(partition.partitions.size());

        // One subsystem per child partition
        for (IdxT child = 0; child < partition.partitions.size(); ++child)
        {
          DataT& subsystem    = system.subsystems[child];
          subsystem.freq_base = system.freq_base;
          subsystem.va_base   = system.va_base;
          subsystem.id        = prefix + std::to_string(child);
          subsystem.level     = system.level + 1;
          buildSystem(partition.partitions[child], subsystem);
        }
      }
      else
      {
        const IdxT leaf = leaf_systems_.size();
        leaf_systems_.push_back(&system);
        addBusList(partition.internal, partition.name, true, leaf);
        addBusList(partition.external, partition.name, false, leaf);

        // Whether each signal group has a bus, and all its buses in this leaf
        std::vector<bool> group_has_bus(device_group_.size(), false);
        std::vector<bool> group_all_listed(device_group_.size(), true);
        for (IdxT device = 0; device < device_group_.size(); ++device)
        {
          const IdxT               group = device_group_[device];
          const std::vector<IdxT>& buses = device_buses_[device];
          for (IdxT entry = 0; entry < buses.size(); ++entry)
          {
            const IdxT bus          = buses[entry];
            group_has_bus[group]    = true;
            group_all_listed[group] = group_all_listed[group] && bus_last_leaf_[bus] == leaf;
          }
        }

        // Signal groups not placed yet that have all their buses in this leaf
        for (IdxT group = 0; group < device_group_.size(); ++group)
        {
          if (device_group_[group] == group && group_leaf_[group] == INVALID_INDEX<IdxT>
              && group_has_bus[group] && group_all_listed[group])
          {
            group_leaf_[group] = leaf;
          }
        }
      }
    }

    /**
     * @brief Record the buses of one list of a leaf partition.
     *
     * `internal` tells whether `buses` is the internal or the external list of
     * leaf `leaf`. A bus internal to a leaf may appear in no other list, and an
     * external bus at most once per leaf. Leaves are listed one after the
     * other, so a bus repeated within `leaf` already has `leaf` as its last
     * leaf.
     */
    template <typename real_type, typename index_type>
    void PartitionPlacement<real_type, index_type>::addBusList(const std::vector<IdxT>& buses,
                                                               const std::string&       name,
                                                               bool                     internal,
                                                               IdxT                     leaf)
    {
      for (const IdxT bus_id : buses)
      {
        checks_.check(bus_index_.contains(bus_id),
                      std::format("{} lists unknown bus {}", name, bus_id));
        if (bus_index_.contains(bus_id))
        {
          const IdxT bus      = bus_index_.at(bus_id);
          const bool repeated = bus_internal_leaf_[bus] != INVALID_INDEX<IdxT>
                                || (internal && bus_last_leaf_[bus] != INVALID_INDEX<IdxT>)
                                || bus_last_leaf_[bus] == leaf;
          checks_.check(!repeated,
                        std::format("{} repeats bus {}, or the bus is internal to two partitions"
                                    " or both internal and external",
                                    name,
                                    bus_id));

          bus_last_leaf_[bus] = leaf;
          if (internal)
          {
            bus_internal_leaf_[bus] = leaf;
          }
        }
      }
    }

    /**
     * @brief Copy the buses, signals and devices of `leaf` from the flat case into `system`
     *
     * `leaf` is INVALID_INDEX for the top system, which gets the external
     * buses and the signals of no leaf. Device types are in the order of
     * addAllDevices().
     */
    template <typename real_type, typename index_type>
    void PartitionPlacement<real_type, index_type>::fillSystem(IdxT leaf, DataT& system) const
    {
      for (IdxT bus = 0; bus < data_.bus.size(); ++bus)
      {
        if (bus_internal_leaf_[bus] == leaf)
        {
          system.bus.push_back(data_.bus[bus]);
        }
      }

      for (IdxT signal = 0; signal < data_.signal.size(); ++signal)
      {
        if (signal_leaf_[signal] == leaf)
        {
          system.signal.push_back(data_.signal[signal]);
        }
      }

      IdxT device = 0;
      copyDevices(data_.branch, leaf, system.branch, device);
      copyDevices(data_.regca, leaf, system.regca, device);
      copyDevices(data_.cbest, leaf, system.cbest, device);
      copyDevices(data_.cimtr3, leaf, system.cimtr3, device);
      copyDevices(data_.cstatt, leaf, system.cstatt, device);
      copyDevices(data_.csvgn1, leaf, system.csvgn1, device);
      copyDevices(data_.pv1g, leaf, system.pv1g, device);
      copyDevices(data_.pvd1, leaf, system.pvd1, device);
      copyDevices(data_.regcc, leaf, system.regcc, device);
      copyDevices(data_.regfma1, leaf, system.regfma1, device);
      copyDevices(data_.regfmb1, leaf, system.regfmb1, device);
      copyDevices(data_.svcwsc, leaf, system.svcwsc, device);
      copyDevices(data_.wt2g1, leaf, system.wt2g1, device);
      copyDevices(data_.wt3g1, leaf, system.wt3g1, device);
      copyDevices(data_.wt4g1, leaf, system.wt4g1, device);
      copyDevices(data_.reecb, leaf, system.reecb, device);
      copyDevices(data_.wtgta, leaf, system.wtgta, device);
      copyDevices(data_.wtgara, leaf, system.wtgara, device);
      copyDevices(data_.wtgtrqa, leaf, system.wtgtrqa, device);
      copyDevices(data_.wtgpta, leaf, system.wtgpta, device);
      copyDevices(data_.wt2e1, leaf, system.wt2e1, device);
      copyDevices(data_.wt12t1, leaf, system.wt12t1, device);
      copyDevices(data_.wt12a1, leaf, system.wt12a1, device);
      copyDevices(data_.wt3e1, leaf, system.wt3e1, device);
      copyDevices(data_.wt3t1, leaf, system.wt3t1, device);
      copyDevices(data_.wt3p1, leaf, system.wt3p1, device);
      copyDevices(data_.pv1e, leaf, system.pv1e, device);
      copyDevices(data_.reecc, leaf, system.reecc, device);
      copyDevices(data_.wt4e1, leaf, system.wt4e1, device);
      copyDevices(data_.repca, leaf, system.repca, device);
      copyDevices(data_.lcfb1, leaf, system.lcfb1, device);
      copyDevices(data_.var2, leaf, system.var2, device);
      copyDevices(data_.genrou, leaf, system.genrou, device);
      copyDevices(data_.gensal, leaf, system.gensal, device);
      copyDevices(data_.genclassical, leaf, system.genclassical, device);
      copyDevices(data_.genpwfluxdecay, leaf, system.genpwfluxdecay, device);
      copyDevices(data_.genpwtwoaxis, leaf, system.genpwtwoaxis, device);
      copyDevices(data_.genqec, leaf, system.genqec, device);
      copyDevices(data_.genroe, leaf, system.genroe, device);
      copyDevices(data_.gensae, leaf, system.gensae, device);
      copyDevices(data_.gentpf, leaf, system.gentpf, device);
      copyDevices(data_.gentpj, leaf, system.gentpj, device);
      copyDevices(data_.gentra, leaf, system.gentra, device);
      copyDevices(data_.loadz, leaf, system.loadz, device);
      copyDevices(data_.loadzip, leaf, system.loadzip, device);
      copyDevices(data_.cim5, leaf, system.cim5, device);
      copyDevices(data_.dlight, leaf, system.dlight, device);
      copyDevices(data_.extl, leaf, system.extl, device);
      copyDevices(data_.ieel, leaf, system.ieel, device);
      copyDevices(data_.ldfr, leaf, system.ldfr, device);
      copyDevices(data_.wscc, leaf, system.wscc, device);
      copyDevices(data_.gov, leaf, system.gov, device);
      copyDevices(data_.esdc1a, leaf, system.esdc1a, device);
      copyDevices(data_.gastpti, leaf, system.gastpti, device);
      copyDevices(data_.hygov, leaf, system.hygov, device);
      copyDevices(data_.gastge, leaf, system.gastge, device);
      copyDevices(data_.gpwscc, leaf, system.gpwscc, device);
      copyDevices(data_.hyg3, leaf, system.hyg3, device);
      copyDevices(data_.hygovr, leaf, system.hygovr, device);
      copyDevices(data_.ieeeg3, leaf, system.ieeeg3, device);
      copyDevices(data_.ieesgo, leaf, system.ieesgo, device);
      copyDevices(data_.isogov1, leaf, system.isogov1, device);
      copyDevices(data_.pidgov, leaf, system.pidgov, device);
      copyDevices(data_.turczt, leaf, system.turczt, device);
      copyDevices(data_.ucbgt, leaf, system.ucbgt, device);
      copyDevices(data_.urgs3t, leaf, system.urgs3t, device);
      copyDevices(data_.w2301, leaf, system.w2301, device);
      copyDevices(data_.wehgov, leaf, system.wehgov, device);
      copyDevices(data_.wpidhy, leaf, system.wpidhy, device);
      copyDevices(data_.wshydd, leaf, system.wshydd, device);
      copyDevices(data_.wsieg1, leaf, system.wsieg1, device);
      copyDevices(data_.exciter, leaf, system.exciter, device);
      copyDevices(data_.sexspti, leaf, system.sexspti, device);
      copyDevices(data_.emac1t, leaf, system.emac1t, device);
      copyDevices(data_.esac1a, leaf, system.esac1a, device);
      copyDevices(data_.esac2a, leaf, system.esac2a, device);
      copyDevices(data_.esac3a, leaf, system.esac3a, device);
      copyDevices(data_.esac4a, leaf, system.esac4a, device);
      copyDevices(data_.esac5a, leaf, system.esac5a, device);
      copyDevices(data_.esac7b, leaf, system.esac7b, device);
      copyDevices(data_.esac8b, leaf, system.esac8b, device);
      copyDevices(data_.esdc3a, leaf, system.esdc3a, device);
      copyDevices(data_.esdc4b, leaf, system.esdc4b, device);
      copyDevices(data_.esst1a, leaf, system.esst1a, device);
      copyDevices(data_.esst2a, leaf, system.esst2a, device);
      copyDevices(data_.esst3a, leaf, system.esst3a, device);
      copyDevices(data_.esst5b, leaf, system.esst5b, device);
      copyDevices(data_.esst6b, leaf, system.esst6b, device);
      copyDevices(data_.esst7b, leaf, system.esst7b, device);
      copyDevices(data_.ex2000, leaf, system.ex2000, device);
      copyDevices(data_.exbas, leaf, system.exbas, device);
      copyDevices(data_.exbbc, leaf, system.exbbc, device);
      copyDevices(data_.exeli, leaf, system.exeli, device);
      copyDevices(data_.exst2, leaf, system.exst2, device);
      copyDevices(data_.exst3, leaf, system.exst3, device);
      copyDevices(data_.ieeet3, leaf, system.ieeet3, device);
      copyDevices(data_.ivoex, leaf, system.ivoex, device);
      copyDevices(data_.rexs, leaf, system.rexs, device);
      copyDevices(data_.texs, leaf, system.texs, device);
      copyDevices(data_.urst5t, leaf, system.urst5t, device);
      copyDevices(data_.stabilizer, leaf, system.stabilizer, device);
      copyDevices(data_.iee2st, leaf, system.iee2st, device);
      copyDevices(data_.maxex2, leaf, system.maxex2, device);
      copyDevices(data_.mnlex1, leaf, system.mnlex1, device);
      copyDevices(data_.oel3c, leaf, system.oel3c, device);
      copyDevices(data_.pss2a, leaf, system.pss2a, device);
      copyDevices(data_.pss3b, leaf, system.pss3b, device);
      copyDevices(data_.pss4b, leaf, system.pss4b, device);
      copyDevices(data_.pss5c, leaf, system.pss5c, device);
      copyDevices(data_.psssh, leaf, system.psssh, device);
      copyDevices(data_.st2cut, leaf, system.st2cut, device);
      copyDevices(data_.stab2a, leaf, system.stab2a, device);
      copyDevices(data_.stab4, leaf, system.stab4, device);
      copyDevices(data_.stbsvc, leaf, system.stbsvc, device);
      copyDevices(data_.uel1, leaf, system.uel1, device);
      copyDevices(data_.uel2, leaf, system.uel2, device);
      copyDevices(data_.constant_source, leaf, system.constant_source, device);
      copyDevices(data_.function_source, leaf, system.function_source, device);

      // A type missing above would leave devices uncopied.
      if (device != device_labels_.size())
      {
        Log::error() << "Device types of fillSystem and addAllDevices differ\n";
        throw std::runtime_error("PartitionPlacement::apply failed");
      }
    }

    /**
     * @brief Copy the devices of one type whose signal group is placed in `leaf`
     *
     * `device` numbers the devices of all types, as in addAllDevices().
     */
    template <typename real_type, typename index_type>
    template <class DeviceDataT>
    void PartitionPlacement<real_type, index_type>::copyDevices(
        const std::vector<DeviceDataT>& devices,
        IdxT                            leaf,
        std::vector<DeviceDataT>&       system_devices,
        IdxT&                           device) const
    {
      for (const auto& device_data : devices)
      {
        // Device types listed in another order than in addAllDevices() would
        // give devices the groups of others.
        if (device >= device_labels_.size() || device_labels_[device] != device_data.label())
        {
          Log::error() << "Device " << device_data.label()
                       << " is out of order in fillSystem compared to addAllDevices\n";
          throw std::runtime_error("PartitionPlacement::apply failed");
        }

        const IdxT group = device_group_[device];
        if (group_leaf_[group] == leaf)
        {
          system_devices.push_back(device_data);
        }
        ++device;
      }
    }

    template class PartitionPlacement<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
