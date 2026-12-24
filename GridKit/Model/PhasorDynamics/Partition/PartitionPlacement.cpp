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
      addDevices(data_.chsvct);
      addDevices(data_.cimtr1);
      addDevices(data_.cimtr3);
      addDevices(data_.cstatt);
      addDevices(data_.csvgn1);
      addDevices(data_.csvgn3);
      addDevices(data_.csvgn5);
      addDevices(data_.csvgn6);
      addDevices(data_.dera);
      addDevices(data_.dgpv);
      addDevices(data_.genind);
      addDevices(data_.genwri);
      addDevices(data_.gewtg);
      addDevices(data_.pv1g);
      addDevices(data_.pvd1);
      addDevices(data_.regcb);
      addDevices(data_.regcc);
      addDevices(data_.regfma1);
      addDevices(data_.regfmb1);
      addDevices(data_.regfmc1);
      addDevices(data_.stcon);
      addDevices(data_.svcwsc);
      addDevices(data_.svsmo1);
      addDevices(data_.svsmo3);
      addDevices(data_.vhvdc1);
      addDevices(data_.vhvdc2);
      addDevices(data_.vscdct);
      addDevices(data_.vwscc);
      addDevices(data_.wt1g);
      addDevices(data_.wt1g1);
      addDevices(data_.wt2g);
      addDevices(data_.wt2g1);
      addDevices(data_.wt3g);
      addDevices(data_.wt3g1);
      addDevices(data_.wt3g2);
      addDevices(data_.wt4g);
      addDevices(data_.wt4g1);
      addDevices(data_.reecb);
      addDevices(data_.wtdta1);
      addDevices(data_.wtgta);
      addDevices(data_.wtgtb);
      addDevices(data_.wtgara);
      addDevices(data_.wtgtrqa);
      addDevices(data_.wtgpta);
      addDevices(data_.wtgptb);
      addDevices(data_.wt2e);
      addDevices(data_.wt2e1);
      addDevices(data_.wt1t);
      addDevices(data_.wt12t1);
      addDevices(data_.wt2p);
      addDevices(data_.wt12a1);
      addDevices(data_.wt3e1);
      addDevices(data_.wt4e);
      addDevices(data_.wt4e1);
      addDevices(data_.exwtg1);
      addDevices(data_.exwtge);
      addDevices(data_.ewtgfc);
      addDevices(data_.wndtge);
      addDevices(data_.wndtrb);
      addDevices(data_.wt3t);
      addDevices(data_.wt3t1);
      addDevices(data_.wt3p1);
      addDevices(data_.wt4t);
      addDevices(data_.pv1e);
      addDevices(data_.reeca);
      addDevices(data_.reecc);
      addDevices(data_.reecd);
      addDevices(data_.reece);
      addDevices(data_.repca);
      addDevices(data_.wtgwgoa);
      addDevices(data_.lcfb1);
      addDevices(data_.lcfb1pti);
      addDevices(data_.pauxss1a);
      addDevices(data_.pf1);
      addDevices(data_.pf2);
      addDevices(data_.repcb);
      addDevices(data_.repcc);
      addDevices(data_.repcd);
      addDevices(data_.repcgfmc1);
      addDevices(data_.var1);
      addDevices(data_.var2);
      addDevices(data_.genrou);
      addDevices(data_.gensal);
      addDevices(data_.genclassical);
      addDevices(data_.genpwfluxdecay);
      addDevices(data_.genpwtwoaxis);
      addDevices(data_.genqec);
      addDevices(data_.genqej);
      addDevices(data_.genroe);
      addDevices(data_.gensae);
      addDevices(data_.gentpf);
      addDevices(data_.gentpj);
      addDevices(data_.gentra);
      addDevices(data_.loadz);
      addDevices(data_.loadzip);
      addDevices(data_.bpainductionmotori);
      addDevices(data_.bpatypela);
      addDevices(data_.bpatypelb);
      addDevices(data_.cim5);
      addDevices(data_.cim5ptr);
      addDevices(data_.cim6);
      addDevices(data_.cimtr2);
      addDevices(data_.cimw);
      addDevices(data_.cmld);
      addDevices(data_.cmpldw);
      addDevices(data_.cmpldwnf);
      addDevices(data_.dlight);
      addDevices(data_.extl);
      addDevices(data_.ieel);
      addDevices(data_.indmot1p);
      addDevices(data_.indmot1pptr);
      addDevices(data_.indmot3pa);
      addDevices(data_.ld1pac);
      addDevices(data_.ldelec);
      addDevices(data_.ldev1);
      addDevices(data_.ldfr);
      addDevices(data_.ldvfda);
      addDevices(data_.motor1);
      addDevices(data_.motorc);
      addDevices(data_.motorcmp);
      addDevices(data_.motorw);
      addDevices(data_.motorx);
      addDevices(data_.perc1);
      addDevices(data_.perc2);
      addDevices(data_.wscc);
      addDevices(data_.gov);
      addDevices(data_.esdc1a);
      addDevices(data_.gastpti);
      addDevices(data_.hygov);
      addDevices(data_.bbgov1);
      addDevices(data_.bpagg);
      addDevices(data_.bpagh);
      addDevices(data_.bpagsta);
      addDevices(data_.bpagstb);
      addDevices(data_.bpagstc);
      addDevices(data_.bpagwtw);
      addDevices(data_.ccbt1);
      addDevices(data_.crcmgv);
      addDevices(data_.degov);
      addDevices(data_.degov1);
      addDevices(data_.g2wscc);
      addDevices(data_.gast2a);
      addDevices(data_.gast2aair);
      addDevices(data_.gastd);
      addDevices(data_.gastge);
      addDevices(data_.gastwd);
      addDevices(data_.gastwdair);
      addDevices(data_.ggov1);
      addDevices(data_.ggov2);
      addDevices(data_.ggov3);
      addDevices(data_.gpwscc);
      addDevices(data_.h6b);
      addDevices(data_.h6e);
      addDevices(data_.hrsgsimple);
      addDevices(data_.hyg3);
      addDevices(data_.hygov2);
      addDevices(data_.hygov4);
      addDevices(data_.hygovd);
      addDevices(data_.hygovr);
      addDevices(data_.ieeeg1);
      addDevices(data_.ieeeg1pid);
      addDevices(data_.ieeeg2);
      addDevices(data_.ieeeg3);
      addDevices(data_.ieeeg3ge);
      addDevices(data_.ieesgo);
      addDevices(data_.ieesgod);
      addDevices(data_.isogov1);
      addDevices(data_.pidgov);
      addDevices(data_.tgov1d);
      addDevices(data_.tgov2);
      addDevices(data_.tgov3);
      addDevices(data_.tgov5);
      addDevices(data_.turczt);
      addDevices(data_.ucbgt);
      addDevices(data_.uccpss);
      addDevices(data_.uhrsg);
      addDevices(data_.urgs3t);
      addDevices(data_.w2301);
      addDevices(data_.wehgov);
      addDevices(data_.wesgov);
      addDevices(data_.wpidhy);
      addDevices(data_.wshydd);
      addDevices(data_.wshygp);
      addDevices(data_.wsieg1);
      addDevices(data_.exciter);
      addDevices(data_.sexspti);
      addDevices(data_.ac10c);
      addDevices(data_.ac11c);
      addDevices(data_.ac1c);
      addDevices(data_.ac2c);
      addDevices(data_.ac3c);
      addDevices(data_.ac4c);
      addDevices(data_.ac5c);
      addDevices(data_.ac6c);
      addDevices(data_.ac7c);
      addDevices(data_.ac8b);
      addDevices(data_.ac8c);
      addDevices(data_.ac9c);
      addDevices(data_.bbsex1);
      addDevices(data_.bpaea);
      addDevices(data_.bpaeb);
      addDevices(data_.bpaec);
      addDevices(data_.bpaed);
      addDevices(data_.bpaef);
      addDevices(data_.bpaeg);
      addDevices(data_.bpaej);
      addDevices(data_.bpaek);
      addDevices(data_.bpafa);
      addDevices(data_.bpafb);
      addDevices(data_.bpafc);
      addDevices(data_.bpafd);
      addDevices(data_.bpafe);
      addDevices(data_.bpaff);
      addDevices(data_.bpafg);
      addDevices(data_.bpafh);
      addDevices(data_.bpafj);
      addDevices(data_.bpafk);
      addDevices(data_.bpafl);
      addDevices(data_.celin);
      addDevices(data_.dc1c);
      addDevices(data_.dc2c);
      addDevices(data_.dc4c);
      addDevices(data_.emac1t);
      addDevices(data_.esac1a);
      addDevices(data_.esac2a);
      addDevices(data_.esac3a);
      addDevices(data_.esac4a);
      addDevices(data_.esac5a);
      addDevices(data_.esac6a);
      addDevices(data_.esac7b);
      addDevices(data_.esac8b);
      addDevices(data_.esac8bge);
      addDevices(data_.esdc2a);
      addDevices(data_.esdc3a);
      addDevices(data_.esdc4b);
      addDevices(data_.esst1a);
      addDevices(data_.esst2a);
      addDevices(data_.esst3a);
      addDevices(data_.esst4b);
      addDevices(data_.esst5b);
      addDevices(data_.esst6b);
      addDevices(data_.esst7b);
      addDevices(data_.esurry);
      addDevices(data_.ex2000);
      addDevices(data_.exac1);
      addDevices(data_.exac1a);
      addDevices(data_.exac1m);
      addDevices(data_.exac2);
      addDevices(data_.exac3);
      addDevices(data_.exac3a);
      addDevices(data_.exac4);
      addDevices(data_.exac6a);
      addDevices(data_.exac8b);
      addDevices(data_.exbas);
      addDevices(data_.exbbc);
      addDevices(data_.exdc1);
      addDevices(data_.exdc2a);
      addDevices(data_.exdc2ge);
      addDevices(data_.exdc2pti);
      addDevices(data_.exdc4);
      addDevices(data_.exeli);
      addDevices(data_.exivo);
      addDevices(data_.expic1);
      addDevices(data_.exst1ge);
      addDevices(data_.exst1pti);
      addDevices(data_.exst2);
      addDevices(data_.exst2a);
      addDevices(data_.exst3);
      addDevices(data_.exst3a);
      addDevices(data_.exst4b);
      addDevices(data_.ieeet2);
      addDevices(data_.ieeet3);
      addDevices(data_.ieeet4);
      addDevices(data_.ieeet5);
      addDevices(data_.ieeex1);
      addDevices(data_.ieeex2);
      addDevices(data_.ieeex3);
      addDevices(data_.ieeex4);
      addDevices(data_.ieet1a);
      addDevices(data_.ieet1b);
      addDevices(data_.ieet5a);
      addDevices(data_.ieex2a);
      addDevices(data_.ivoex);
      addDevices(data_.mexs);
      addDevices(data_.rexs);
      addDevices(data_.rexsy1);
      addDevices(data_.rexsys);
      addDevices(data_.scrx);
      addDevices(data_.sexsge);
      addDevices(data_.st10c);
      addDevices(data_.st1c);
      addDevices(data_.st2c);
      addDevices(data_.st3c);
      addDevices(data_.st4c);
      addDevices(data_.st5c);
      addDevices(data_.st6c);
      addDevices(data_.st6cpti);
      addDevices(data_.st7c);
      addDevices(data_.st8c);
      addDevices(data_.st9c);
      addDevices(data_.texs);
      addDevices(data_.urst5t);
      addDevices(data_.stabilizer);
      addDevices(data_.basoel2);
      addDevices(data_.bpasf);
      addDevices(data_.iee2st);
      addDevices(data_.ivost);
      addDevices(data_.maxex1);
      addDevices(data_.maxex2);
      addDevices(data_.mnlex1);
      addDevices(data_.mnlex2);
      addDevices(data_.mnlex3);
      addDevices(data_.oel1);
      addDevices(data_.oel1b);
      addDevices(data_.oel2c);
      addDevices(data_.oel3c);
      addDevices(data_.oel4c);
      addDevices(data_.oel5c);
      addDevices(data_.pfqrg);
      addDevices(data_.pss1a);
      addDevices(data_.pss2a);
      addDevices(data_.pss2b);
      addDevices(data_.pss2c);
      addDevices(data_.pss3b);
      addDevices(data_.pss3c);
      addDevices(data_.pss4b);
      addDevices(data_.pss4c);
      addDevices(data_.pss5c);
      addDevices(data_.pss6c);
      addDevices(data_.pss7c);
      addDevices(data_.psssb);
      addDevices(data_.psssh);
      addDevices(data_.ptist1);
      addDevices(data_.ptist3);
      addDevices(data_.scl1c);
      addDevices(data_.scl2c);
      addDevices(data_.st2cut);
      addDevices(data_.stab1);
      addDevices(data_.stab2a);
      addDevices(data_.stab3);
      addDevices(data_.stab4);
      addDevices(data_.stbsvc);
      addDevices(data_.uel1);
      addDevices(data_.uel2);
      addDevices(data_.uel2c);
      addDevices(data_.wsccst);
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
      top.chsvct.clear();
      top.cimtr1.clear();
      top.cimtr3.clear();
      top.cstatt.clear();
      top.csvgn1.clear();
      top.csvgn3.clear();
      top.csvgn5.clear();
      top.csvgn6.clear();
      top.dera.clear();
      top.dgpv.clear();
      top.genind.clear();
      top.genwri.clear();
      top.gewtg.clear();
      top.pv1g.clear();
      top.pvd1.clear();
      top.regcb.clear();
      top.regcc.clear();
      top.regfma1.clear();
      top.regfmb1.clear();
      top.regfmc1.clear();
      top.stcon.clear();
      top.svcwsc.clear();
      top.svsmo1.clear();
      top.svsmo3.clear();
      top.vhvdc1.clear();
      top.vhvdc2.clear();
      top.vscdct.clear();
      top.vwscc.clear();
      top.wt1g.clear();
      top.wt1g1.clear();
      top.wt2g.clear();
      top.wt2g1.clear();
      top.wt3g.clear();
      top.wt3g1.clear();
      top.wt3g2.clear();
      top.wt4g.clear();
      top.wt4g1.clear();
      top.reecb.clear();
      top.wtdta1.clear();
      top.wtgta.clear();
      top.wtgtb.clear();
      top.wtgara.clear();
      top.wtgtrqa.clear();
      top.wtgpta.clear();
      top.wtgptb.clear();
      top.wt2e.clear();
      top.wt2e1.clear();
      top.wt1t.clear();
      top.wt12t1.clear();
      top.wt2p.clear();
      top.wt12a1.clear();
      top.wt3e1.clear();
      top.wt4e.clear();
      top.wt4e1.clear();
      top.exwtg1.clear();
      top.exwtge.clear();
      top.ewtgfc.clear();
      top.wndtge.clear();
      top.wndtrb.clear();
      top.wt3t.clear();
      top.wt3t1.clear();
      top.wt3p1.clear();
      top.wt4t.clear();
      top.pv1e.clear();
      top.reeca.clear();
      top.reecc.clear();
      top.reecd.clear();
      top.reece.clear();
      top.repca.clear();
      top.wtgwgoa.clear();
      top.lcfb1.clear();
      top.lcfb1pti.clear();
      top.pauxss1a.clear();
      top.pf1.clear();
      top.pf2.clear();
      top.repcb.clear();
      top.repcc.clear();
      top.repcd.clear();
      top.repcgfmc1.clear();
      top.var1.clear();
      top.var2.clear();
      top.genrou.clear();
      top.gensal.clear();
      top.genclassical.clear();
      top.genpwfluxdecay.clear();
      top.genpwtwoaxis.clear();
      top.genqec.clear();
      top.genqej.clear();
      top.genroe.clear();
      top.gensae.clear();
      top.gentpf.clear();
      top.gentpj.clear();
      top.gentra.clear();
      top.loadz.clear();
      top.loadzip.clear();
      top.bpainductionmotori.clear();
      top.bpatypela.clear();
      top.bpatypelb.clear();
      top.cim5.clear();
      top.cim5ptr.clear();
      top.cim6.clear();
      top.cimtr2.clear();
      top.cimw.clear();
      top.cmld.clear();
      top.cmpldw.clear();
      top.cmpldwnf.clear();
      top.dlight.clear();
      top.extl.clear();
      top.ieel.clear();
      top.indmot1p.clear();
      top.indmot1pptr.clear();
      top.indmot3pa.clear();
      top.ld1pac.clear();
      top.ldelec.clear();
      top.ldev1.clear();
      top.ldfr.clear();
      top.ldvfda.clear();
      top.motor1.clear();
      top.motorc.clear();
      top.motorcmp.clear();
      top.motorw.clear();
      top.motorx.clear();
      top.perc1.clear();
      top.perc2.clear();
      top.wscc.clear();
      top.gov.clear();
      top.esdc1a.clear();
      top.gastpti.clear();
      top.hygov.clear();
      top.bbgov1.clear();
      top.bpagg.clear();
      top.bpagh.clear();
      top.bpagsta.clear();
      top.bpagstb.clear();
      top.bpagstc.clear();
      top.bpagwtw.clear();
      top.ccbt1.clear();
      top.crcmgv.clear();
      top.degov.clear();
      top.degov1.clear();
      top.g2wscc.clear();
      top.gast2a.clear();
      top.gast2aair.clear();
      top.gastd.clear();
      top.gastge.clear();
      top.gastwd.clear();
      top.gastwdair.clear();
      top.ggov1.clear();
      top.ggov2.clear();
      top.ggov3.clear();
      top.gpwscc.clear();
      top.h6b.clear();
      top.h6e.clear();
      top.hrsgsimple.clear();
      top.hyg3.clear();
      top.hygov2.clear();
      top.hygov4.clear();
      top.hygovd.clear();
      top.hygovr.clear();
      top.ieeeg1.clear();
      top.ieeeg1pid.clear();
      top.ieeeg2.clear();
      top.ieeeg3.clear();
      top.ieeeg3ge.clear();
      top.ieesgo.clear();
      top.ieesgod.clear();
      top.isogov1.clear();
      top.pidgov.clear();
      top.tgov1d.clear();
      top.tgov2.clear();
      top.tgov3.clear();
      top.tgov5.clear();
      top.turczt.clear();
      top.ucbgt.clear();
      top.uccpss.clear();
      top.uhrsg.clear();
      top.urgs3t.clear();
      top.w2301.clear();
      top.wehgov.clear();
      top.wesgov.clear();
      top.wpidhy.clear();
      top.wshydd.clear();
      top.wshygp.clear();
      top.wsieg1.clear();
      top.exciter.clear();
      top.sexspti.clear();
      top.ac10c.clear();
      top.ac11c.clear();
      top.ac1c.clear();
      top.ac2c.clear();
      top.ac3c.clear();
      top.ac4c.clear();
      top.ac5c.clear();
      top.ac6c.clear();
      top.ac7c.clear();
      top.ac8b.clear();
      top.ac8c.clear();
      top.ac9c.clear();
      top.bbsex1.clear();
      top.bpaea.clear();
      top.bpaeb.clear();
      top.bpaec.clear();
      top.bpaed.clear();
      top.bpaef.clear();
      top.bpaeg.clear();
      top.bpaej.clear();
      top.bpaek.clear();
      top.bpafa.clear();
      top.bpafb.clear();
      top.bpafc.clear();
      top.bpafd.clear();
      top.bpafe.clear();
      top.bpaff.clear();
      top.bpafg.clear();
      top.bpafh.clear();
      top.bpafj.clear();
      top.bpafk.clear();
      top.bpafl.clear();
      top.celin.clear();
      top.dc1c.clear();
      top.dc2c.clear();
      top.dc4c.clear();
      top.emac1t.clear();
      top.esac1a.clear();
      top.esac2a.clear();
      top.esac3a.clear();
      top.esac4a.clear();
      top.esac5a.clear();
      top.esac6a.clear();
      top.esac7b.clear();
      top.esac8b.clear();
      top.esac8bge.clear();
      top.esdc2a.clear();
      top.esdc3a.clear();
      top.esdc4b.clear();
      top.esst1a.clear();
      top.esst2a.clear();
      top.esst3a.clear();
      top.esst4b.clear();
      top.esst5b.clear();
      top.esst6b.clear();
      top.esst7b.clear();
      top.esurry.clear();
      top.ex2000.clear();
      top.exac1.clear();
      top.exac1a.clear();
      top.exac1m.clear();
      top.exac2.clear();
      top.exac3.clear();
      top.exac3a.clear();
      top.exac4.clear();
      top.exac6a.clear();
      top.exac8b.clear();
      top.exbas.clear();
      top.exbbc.clear();
      top.exdc1.clear();
      top.exdc2a.clear();
      top.exdc2ge.clear();
      top.exdc2pti.clear();
      top.exdc4.clear();
      top.exeli.clear();
      top.exivo.clear();
      top.expic1.clear();
      top.exst1ge.clear();
      top.exst1pti.clear();
      top.exst2.clear();
      top.exst2a.clear();
      top.exst3.clear();
      top.exst3a.clear();
      top.exst4b.clear();
      top.ieeet2.clear();
      top.ieeet3.clear();
      top.ieeet4.clear();
      top.ieeet5.clear();
      top.ieeex1.clear();
      top.ieeex2.clear();
      top.ieeex3.clear();
      top.ieeex4.clear();
      top.ieet1a.clear();
      top.ieet1b.clear();
      top.ieet5a.clear();
      top.ieex2a.clear();
      top.ivoex.clear();
      top.mexs.clear();
      top.rexs.clear();
      top.rexsy1.clear();
      top.rexsys.clear();
      top.scrx.clear();
      top.sexsge.clear();
      top.st10c.clear();
      top.st1c.clear();
      top.st2c.clear();
      top.st3c.clear();
      top.st4c.clear();
      top.st5c.clear();
      top.st6c.clear();
      top.st6cpti.clear();
      top.st7c.clear();
      top.st8c.clear();
      top.st9c.clear();
      top.texs.clear();
      top.urst5t.clear();
      top.stabilizer.clear();
      top.basoel2.clear();
      top.bpasf.clear();
      top.iee2st.clear();
      top.ivost.clear();
      top.maxex1.clear();
      top.maxex2.clear();
      top.mnlex1.clear();
      top.mnlex2.clear();
      top.mnlex3.clear();
      top.oel1.clear();
      top.oel1b.clear();
      top.oel2c.clear();
      top.oel3c.clear();
      top.oel4c.clear();
      top.oel5c.clear();
      top.pfqrg.clear();
      top.pss1a.clear();
      top.pss2a.clear();
      top.pss2b.clear();
      top.pss2c.clear();
      top.pss3b.clear();
      top.pss3c.clear();
      top.pss4b.clear();
      top.pss4c.clear();
      top.pss5c.clear();
      top.pss6c.clear();
      top.pss7c.clear();
      top.psssb.clear();
      top.psssh.clear();
      top.ptist1.clear();
      top.ptist3.clear();
      top.scl1c.clear();
      top.scl2c.clear();
      top.st2cut.clear();
      top.stab1.clear();
      top.stab2a.clear();
      top.stab3.clear();
      top.stab4.clear();
      top.stbsvc.clear();
      top.uel1.clear();
      top.uel2.clear();
      top.uel2c.clear();
      top.wsccst.clear();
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
      copyDevices(data_.chsvct, leaf, system.chsvct, device);
      copyDevices(data_.cimtr1, leaf, system.cimtr1, device);
      copyDevices(data_.cimtr3, leaf, system.cimtr3, device);
      copyDevices(data_.cstatt, leaf, system.cstatt, device);
      copyDevices(data_.csvgn1, leaf, system.csvgn1, device);
      copyDevices(data_.csvgn3, leaf, system.csvgn3, device);
      copyDevices(data_.csvgn5, leaf, system.csvgn5, device);
      copyDevices(data_.csvgn6, leaf, system.csvgn6, device);
      copyDevices(data_.dera, leaf, system.dera, device);
      copyDevices(data_.dgpv, leaf, system.dgpv, device);
      copyDevices(data_.genind, leaf, system.genind, device);
      copyDevices(data_.genwri, leaf, system.genwri, device);
      copyDevices(data_.gewtg, leaf, system.gewtg, device);
      copyDevices(data_.pv1g, leaf, system.pv1g, device);
      copyDevices(data_.pvd1, leaf, system.pvd1, device);
      copyDevices(data_.regcb, leaf, system.regcb, device);
      copyDevices(data_.regcc, leaf, system.regcc, device);
      copyDevices(data_.regfma1, leaf, system.regfma1, device);
      copyDevices(data_.regfmb1, leaf, system.regfmb1, device);
      copyDevices(data_.regfmc1, leaf, system.regfmc1, device);
      copyDevices(data_.stcon, leaf, system.stcon, device);
      copyDevices(data_.svcwsc, leaf, system.svcwsc, device);
      copyDevices(data_.svsmo1, leaf, system.svsmo1, device);
      copyDevices(data_.svsmo3, leaf, system.svsmo3, device);
      copyDevices(data_.vhvdc1, leaf, system.vhvdc1, device);
      copyDevices(data_.vhvdc2, leaf, system.vhvdc2, device);
      copyDevices(data_.vscdct, leaf, system.vscdct, device);
      copyDevices(data_.vwscc, leaf, system.vwscc, device);
      copyDevices(data_.wt1g, leaf, system.wt1g, device);
      copyDevices(data_.wt1g1, leaf, system.wt1g1, device);
      copyDevices(data_.wt2g, leaf, system.wt2g, device);
      copyDevices(data_.wt2g1, leaf, system.wt2g1, device);
      copyDevices(data_.wt3g, leaf, system.wt3g, device);
      copyDevices(data_.wt3g1, leaf, system.wt3g1, device);
      copyDevices(data_.wt3g2, leaf, system.wt3g2, device);
      copyDevices(data_.wt4g, leaf, system.wt4g, device);
      copyDevices(data_.wt4g1, leaf, system.wt4g1, device);
      copyDevices(data_.reecb, leaf, system.reecb, device);
      copyDevices(data_.wtdta1, leaf, system.wtdta1, device);
      copyDevices(data_.wtgta, leaf, system.wtgta, device);
      copyDevices(data_.wtgtb, leaf, system.wtgtb, device);
      copyDevices(data_.wtgara, leaf, system.wtgara, device);
      copyDevices(data_.wtgtrqa, leaf, system.wtgtrqa, device);
      copyDevices(data_.wtgpta, leaf, system.wtgpta, device);
      copyDevices(data_.wtgptb, leaf, system.wtgptb, device);
      copyDevices(data_.wt2e, leaf, system.wt2e, device);
      copyDevices(data_.wt2e1, leaf, system.wt2e1, device);
      copyDevices(data_.wt1t, leaf, system.wt1t, device);
      copyDevices(data_.wt12t1, leaf, system.wt12t1, device);
      copyDevices(data_.wt2p, leaf, system.wt2p, device);
      copyDevices(data_.wt12a1, leaf, system.wt12a1, device);
      copyDevices(data_.wt3e1, leaf, system.wt3e1, device);
      copyDevices(data_.wt4e, leaf, system.wt4e, device);
      copyDevices(data_.wt4e1, leaf, system.wt4e1, device);
      copyDevices(data_.exwtg1, leaf, system.exwtg1, device);
      copyDevices(data_.exwtge, leaf, system.exwtge, device);
      copyDevices(data_.ewtgfc, leaf, system.ewtgfc, device);
      copyDevices(data_.wndtge, leaf, system.wndtge, device);
      copyDevices(data_.wndtrb, leaf, system.wndtrb, device);
      copyDevices(data_.wt3t, leaf, system.wt3t, device);
      copyDevices(data_.wt3t1, leaf, system.wt3t1, device);
      copyDevices(data_.wt3p1, leaf, system.wt3p1, device);
      copyDevices(data_.wt4t, leaf, system.wt4t, device);
      copyDevices(data_.pv1e, leaf, system.pv1e, device);
      copyDevices(data_.reeca, leaf, system.reeca, device);
      copyDevices(data_.reecc, leaf, system.reecc, device);
      copyDevices(data_.reecd, leaf, system.reecd, device);
      copyDevices(data_.reece, leaf, system.reece, device);
      copyDevices(data_.repca, leaf, system.repca, device);
      copyDevices(data_.wtgwgoa, leaf, system.wtgwgoa, device);
      copyDevices(data_.lcfb1, leaf, system.lcfb1, device);
      copyDevices(data_.lcfb1pti, leaf, system.lcfb1pti, device);
      copyDevices(data_.pauxss1a, leaf, system.pauxss1a, device);
      copyDevices(data_.pf1, leaf, system.pf1, device);
      copyDevices(data_.pf2, leaf, system.pf2, device);
      copyDevices(data_.repcb, leaf, system.repcb, device);
      copyDevices(data_.repcc, leaf, system.repcc, device);
      copyDevices(data_.repcd, leaf, system.repcd, device);
      copyDevices(data_.repcgfmc1, leaf, system.repcgfmc1, device);
      copyDevices(data_.var1, leaf, system.var1, device);
      copyDevices(data_.var2, leaf, system.var2, device);
      copyDevices(data_.genrou, leaf, system.genrou, device);
      copyDevices(data_.gensal, leaf, system.gensal, device);
      copyDevices(data_.genclassical, leaf, system.genclassical, device);
      copyDevices(data_.genpwfluxdecay, leaf, system.genpwfluxdecay, device);
      copyDevices(data_.genpwtwoaxis, leaf, system.genpwtwoaxis, device);
      copyDevices(data_.genqec, leaf, system.genqec, device);
      copyDevices(data_.genqej, leaf, system.genqej, device);
      copyDevices(data_.genroe, leaf, system.genroe, device);
      copyDevices(data_.gensae, leaf, system.gensae, device);
      copyDevices(data_.gentpf, leaf, system.gentpf, device);
      copyDevices(data_.gentpj, leaf, system.gentpj, device);
      copyDevices(data_.gentra, leaf, system.gentra, device);
      copyDevices(data_.loadz, leaf, system.loadz, device);
      copyDevices(data_.loadzip, leaf, system.loadzip, device);
      copyDevices(data_.bpainductionmotori, leaf, system.bpainductionmotori, device);
      copyDevices(data_.bpatypela, leaf, system.bpatypela, device);
      copyDevices(data_.bpatypelb, leaf, system.bpatypelb, device);
      copyDevices(data_.cim5, leaf, system.cim5, device);
      copyDevices(data_.cim5ptr, leaf, system.cim5ptr, device);
      copyDevices(data_.cim6, leaf, system.cim6, device);
      copyDevices(data_.cimtr2, leaf, system.cimtr2, device);
      copyDevices(data_.cimw, leaf, system.cimw, device);
      copyDevices(data_.cmld, leaf, system.cmld, device);
      copyDevices(data_.cmpldw, leaf, system.cmpldw, device);
      copyDevices(data_.cmpldwnf, leaf, system.cmpldwnf, device);
      copyDevices(data_.dlight, leaf, system.dlight, device);
      copyDevices(data_.extl, leaf, system.extl, device);
      copyDevices(data_.ieel, leaf, system.ieel, device);
      copyDevices(data_.indmot1p, leaf, system.indmot1p, device);
      copyDevices(data_.indmot1pptr, leaf, system.indmot1pptr, device);
      copyDevices(data_.indmot3pa, leaf, system.indmot3pa, device);
      copyDevices(data_.ld1pac, leaf, system.ld1pac, device);
      copyDevices(data_.ldelec, leaf, system.ldelec, device);
      copyDevices(data_.ldev1, leaf, system.ldev1, device);
      copyDevices(data_.ldfr, leaf, system.ldfr, device);
      copyDevices(data_.ldvfda, leaf, system.ldvfda, device);
      copyDevices(data_.motor1, leaf, system.motor1, device);
      copyDevices(data_.motorc, leaf, system.motorc, device);
      copyDevices(data_.motorcmp, leaf, system.motorcmp, device);
      copyDevices(data_.motorw, leaf, system.motorw, device);
      copyDevices(data_.motorx, leaf, system.motorx, device);
      copyDevices(data_.perc1, leaf, system.perc1, device);
      copyDevices(data_.perc2, leaf, system.perc2, device);
      copyDevices(data_.wscc, leaf, system.wscc, device);
      copyDevices(data_.gov, leaf, system.gov, device);
      copyDevices(data_.esdc1a, leaf, system.esdc1a, device);
      copyDevices(data_.gastpti, leaf, system.gastpti, device);
      copyDevices(data_.hygov, leaf, system.hygov, device);
      copyDevices(data_.bbgov1, leaf, system.bbgov1, device);
      copyDevices(data_.bpagg, leaf, system.bpagg, device);
      copyDevices(data_.bpagh, leaf, system.bpagh, device);
      copyDevices(data_.bpagsta, leaf, system.bpagsta, device);
      copyDevices(data_.bpagstb, leaf, system.bpagstb, device);
      copyDevices(data_.bpagstc, leaf, system.bpagstc, device);
      copyDevices(data_.bpagwtw, leaf, system.bpagwtw, device);
      copyDevices(data_.ccbt1, leaf, system.ccbt1, device);
      copyDevices(data_.crcmgv, leaf, system.crcmgv, device);
      copyDevices(data_.degov, leaf, system.degov, device);
      copyDevices(data_.degov1, leaf, system.degov1, device);
      copyDevices(data_.g2wscc, leaf, system.g2wscc, device);
      copyDevices(data_.gast2a, leaf, system.gast2a, device);
      copyDevices(data_.gast2aair, leaf, system.gast2aair, device);
      copyDevices(data_.gastd, leaf, system.gastd, device);
      copyDevices(data_.gastge, leaf, system.gastge, device);
      copyDevices(data_.gastwd, leaf, system.gastwd, device);
      copyDevices(data_.gastwdair, leaf, system.gastwdair, device);
      copyDevices(data_.ggov1, leaf, system.ggov1, device);
      copyDevices(data_.ggov2, leaf, system.ggov2, device);
      copyDevices(data_.ggov3, leaf, system.ggov3, device);
      copyDevices(data_.gpwscc, leaf, system.gpwscc, device);
      copyDevices(data_.h6b, leaf, system.h6b, device);
      copyDevices(data_.h6e, leaf, system.h6e, device);
      copyDevices(data_.hrsgsimple, leaf, system.hrsgsimple, device);
      copyDevices(data_.hyg3, leaf, system.hyg3, device);
      copyDevices(data_.hygov2, leaf, system.hygov2, device);
      copyDevices(data_.hygov4, leaf, system.hygov4, device);
      copyDevices(data_.hygovd, leaf, system.hygovd, device);
      copyDevices(data_.hygovr, leaf, system.hygovr, device);
      copyDevices(data_.ieeeg1, leaf, system.ieeeg1, device);
      copyDevices(data_.ieeeg1pid, leaf, system.ieeeg1pid, device);
      copyDevices(data_.ieeeg2, leaf, system.ieeeg2, device);
      copyDevices(data_.ieeeg3, leaf, system.ieeeg3, device);
      copyDevices(data_.ieeeg3ge, leaf, system.ieeeg3ge, device);
      copyDevices(data_.ieesgo, leaf, system.ieesgo, device);
      copyDevices(data_.ieesgod, leaf, system.ieesgod, device);
      copyDevices(data_.isogov1, leaf, system.isogov1, device);
      copyDevices(data_.pidgov, leaf, system.pidgov, device);
      copyDevices(data_.tgov1d, leaf, system.tgov1d, device);
      copyDevices(data_.tgov2, leaf, system.tgov2, device);
      copyDevices(data_.tgov3, leaf, system.tgov3, device);
      copyDevices(data_.tgov5, leaf, system.tgov5, device);
      copyDevices(data_.turczt, leaf, system.turczt, device);
      copyDevices(data_.ucbgt, leaf, system.ucbgt, device);
      copyDevices(data_.uccpss, leaf, system.uccpss, device);
      copyDevices(data_.uhrsg, leaf, system.uhrsg, device);
      copyDevices(data_.urgs3t, leaf, system.urgs3t, device);
      copyDevices(data_.w2301, leaf, system.w2301, device);
      copyDevices(data_.wehgov, leaf, system.wehgov, device);
      copyDevices(data_.wesgov, leaf, system.wesgov, device);
      copyDevices(data_.wpidhy, leaf, system.wpidhy, device);
      copyDevices(data_.wshydd, leaf, system.wshydd, device);
      copyDevices(data_.wshygp, leaf, system.wshygp, device);
      copyDevices(data_.wsieg1, leaf, system.wsieg1, device);
      copyDevices(data_.exciter, leaf, system.exciter, device);
      copyDevices(data_.sexspti, leaf, system.sexspti, device);
      copyDevices(data_.ac10c, leaf, system.ac10c, device);
      copyDevices(data_.ac11c, leaf, system.ac11c, device);
      copyDevices(data_.ac1c, leaf, system.ac1c, device);
      copyDevices(data_.ac2c, leaf, system.ac2c, device);
      copyDevices(data_.ac3c, leaf, system.ac3c, device);
      copyDevices(data_.ac4c, leaf, system.ac4c, device);
      copyDevices(data_.ac5c, leaf, system.ac5c, device);
      copyDevices(data_.ac6c, leaf, system.ac6c, device);
      copyDevices(data_.ac7c, leaf, system.ac7c, device);
      copyDevices(data_.ac8b, leaf, system.ac8b, device);
      copyDevices(data_.ac8c, leaf, system.ac8c, device);
      copyDevices(data_.ac9c, leaf, system.ac9c, device);
      copyDevices(data_.bbsex1, leaf, system.bbsex1, device);
      copyDevices(data_.bpaea, leaf, system.bpaea, device);
      copyDevices(data_.bpaeb, leaf, system.bpaeb, device);
      copyDevices(data_.bpaec, leaf, system.bpaec, device);
      copyDevices(data_.bpaed, leaf, system.bpaed, device);
      copyDevices(data_.bpaef, leaf, system.bpaef, device);
      copyDevices(data_.bpaeg, leaf, system.bpaeg, device);
      copyDevices(data_.bpaej, leaf, system.bpaej, device);
      copyDevices(data_.bpaek, leaf, system.bpaek, device);
      copyDevices(data_.bpafa, leaf, system.bpafa, device);
      copyDevices(data_.bpafb, leaf, system.bpafb, device);
      copyDevices(data_.bpafc, leaf, system.bpafc, device);
      copyDevices(data_.bpafd, leaf, system.bpafd, device);
      copyDevices(data_.bpafe, leaf, system.bpafe, device);
      copyDevices(data_.bpaff, leaf, system.bpaff, device);
      copyDevices(data_.bpafg, leaf, system.bpafg, device);
      copyDevices(data_.bpafh, leaf, system.bpafh, device);
      copyDevices(data_.bpafj, leaf, system.bpafj, device);
      copyDevices(data_.bpafk, leaf, system.bpafk, device);
      copyDevices(data_.bpafl, leaf, system.bpafl, device);
      copyDevices(data_.celin, leaf, system.celin, device);
      copyDevices(data_.dc1c, leaf, system.dc1c, device);
      copyDevices(data_.dc2c, leaf, system.dc2c, device);
      copyDevices(data_.dc4c, leaf, system.dc4c, device);
      copyDevices(data_.emac1t, leaf, system.emac1t, device);
      copyDevices(data_.esac1a, leaf, system.esac1a, device);
      copyDevices(data_.esac2a, leaf, system.esac2a, device);
      copyDevices(data_.esac3a, leaf, system.esac3a, device);
      copyDevices(data_.esac4a, leaf, system.esac4a, device);
      copyDevices(data_.esac5a, leaf, system.esac5a, device);
      copyDevices(data_.esac6a, leaf, system.esac6a, device);
      copyDevices(data_.esac7b, leaf, system.esac7b, device);
      copyDevices(data_.esac8b, leaf, system.esac8b, device);
      copyDevices(data_.esac8bge, leaf, system.esac8bge, device);
      copyDevices(data_.esdc2a, leaf, system.esdc2a, device);
      copyDevices(data_.esdc3a, leaf, system.esdc3a, device);
      copyDevices(data_.esdc4b, leaf, system.esdc4b, device);
      copyDevices(data_.esst1a, leaf, system.esst1a, device);
      copyDevices(data_.esst2a, leaf, system.esst2a, device);
      copyDevices(data_.esst3a, leaf, system.esst3a, device);
      copyDevices(data_.esst4b, leaf, system.esst4b, device);
      copyDevices(data_.esst5b, leaf, system.esst5b, device);
      copyDevices(data_.esst6b, leaf, system.esst6b, device);
      copyDevices(data_.esst7b, leaf, system.esst7b, device);
      copyDevices(data_.esurry, leaf, system.esurry, device);
      copyDevices(data_.ex2000, leaf, system.ex2000, device);
      copyDevices(data_.exac1, leaf, system.exac1, device);
      copyDevices(data_.exac1a, leaf, system.exac1a, device);
      copyDevices(data_.exac1m, leaf, system.exac1m, device);
      copyDevices(data_.exac2, leaf, system.exac2, device);
      copyDevices(data_.exac3, leaf, system.exac3, device);
      copyDevices(data_.exac3a, leaf, system.exac3a, device);
      copyDevices(data_.exac4, leaf, system.exac4, device);
      copyDevices(data_.exac6a, leaf, system.exac6a, device);
      copyDevices(data_.exac8b, leaf, system.exac8b, device);
      copyDevices(data_.exbas, leaf, system.exbas, device);
      copyDevices(data_.exbbc, leaf, system.exbbc, device);
      copyDevices(data_.exdc1, leaf, system.exdc1, device);
      copyDevices(data_.exdc2a, leaf, system.exdc2a, device);
      copyDevices(data_.exdc2ge, leaf, system.exdc2ge, device);
      copyDevices(data_.exdc2pti, leaf, system.exdc2pti, device);
      copyDevices(data_.exdc4, leaf, system.exdc4, device);
      copyDevices(data_.exeli, leaf, system.exeli, device);
      copyDevices(data_.exivo, leaf, system.exivo, device);
      copyDevices(data_.expic1, leaf, system.expic1, device);
      copyDevices(data_.exst1ge, leaf, system.exst1ge, device);
      copyDevices(data_.exst1pti, leaf, system.exst1pti, device);
      copyDevices(data_.exst2, leaf, system.exst2, device);
      copyDevices(data_.exst2a, leaf, system.exst2a, device);
      copyDevices(data_.exst3, leaf, system.exst3, device);
      copyDevices(data_.exst3a, leaf, system.exst3a, device);
      copyDevices(data_.exst4b, leaf, system.exst4b, device);
      copyDevices(data_.ieeet2, leaf, system.ieeet2, device);
      copyDevices(data_.ieeet3, leaf, system.ieeet3, device);
      copyDevices(data_.ieeet4, leaf, system.ieeet4, device);
      copyDevices(data_.ieeet5, leaf, system.ieeet5, device);
      copyDevices(data_.ieeex1, leaf, system.ieeex1, device);
      copyDevices(data_.ieeex2, leaf, system.ieeex2, device);
      copyDevices(data_.ieeex3, leaf, system.ieeex3, device);
      copyDevices(data_.ieeex4, leaf, system.ieeex4, device);
      copyDevices(data_.ieet1a, leaf, system.ieet1a, device);
      copyDevices(data_.ieet1b, leaf, system.ieet1b, device);
      copyDevices(data_.ieet5a, leaf, system.ieet5a, device);
      copyDevices(data_.ieex2a, leaf, system.ieex2a, device);
      copyDevices(data_.ivoex, leaf, system.ivoex, device);
      copyDevices(data_.mexs, leaf, system.mexs, device);
      copyDevices(data_.rexs, leaf, system.rexs, device);
      copyDevices(data_.rexsy1, leaf, system.rexsy1, device);
      copyDevices(data_.rexsys, leaf, system.rexsys, device);
      copyDevices(data_.scrx, leaf, system.scrx, device);
      copyDevices(data_.sexsge, leaf, system.sexsge, device);
      copyDevices(data_.st10c, leaf, system.st10c, device);
      copyDevices(data_.st1c, leaf, system.st1c, device);
      copyDevices(data_.st2c, leaf, system.st2c, device);
      copyDevices(data_.st3c, leaf, system.st3c, device);
      copyDevices(data_.st4c, leaf, system.st4c, device);
      copyDevices(data_.st5c, leaf, system.st5c, device);
      copyDevices(data_.st6c, leaf, system.st6c, device);
      copyDevices(data_.st6cpti, leaf, system.st6cpti, device);
      copyDevices(data_.st7c, leaf, system.st7c, device);
      copyDevices(data_.st8c, leaf, system.st8c, device);
      copyDevices(data_.st9c, leaf, system.st9c, device);
      copyDevices(data_.texs, leaf, system.texs, device);
      copyDevices(data_.urst5t, leaf, system.urst5t, device);
      copyDevices(data_.stabilizer, leaf, system.stabilizer, device);
      copyDevices(data_.basoel2, leaf, system.basoel2, device);
      copyDevices(data_.bpasf, leaf, system.bpasf, device);
      copyDevices(data_.iee2st, leaf, system.iee2st, device);
      copyDevices(data_.ivost, leaf, system.ivost, device);
      copyDevices(data_.maxex1, leaf, system.maxex1, device);
      copyDevices(data_.maxex2, leaf, system.maxex2, device);
      copyDevices(data_.mnlex1, leaf, system.mnlex1, device);
      copyDevices(data_.mnlex2, leaf, system.mnlex2, device);
      copyDevices(data_.mnlex3, leaf, system.mnlex3, device);
      copyDevices(data_.oel1, leaf, system.oel1, device);
      copyDevices(data_.oel1b, leaf, system.oel1b, device);
      copyDevices(data_.oel2c, leaf, system.oel2c, device);
      copyDevices(data_.oel3c, leaf, system.oel3c, device);
      copyDevices(data_.oel4c, leaf, system.oel4c, device);
      copyDevices(data_.oel5c, leaf, system.oel5c, device);
      copyDevices(data_.pfqrg, leaf, system.pfqrg, device);
      copyDevices(data_.pss1a, leaf, system.pss1a, device);
      copyDevices(data_.pss2a, leaf, system.pss2a, device);
      copyDevices(data_.pss2b, leaf, system.pss2b, device);
      copyDevices(data_.pss2c, leaf, system.pss2c, device);
      copyDevices(data_.pss3b, leaf, system.pss3b, device);
      copyDevices(data_.pss3c, leaf, system.pss3c, device);
      copyDevices(data_.pss4b, leaf, system.pss4b, device);
      copyDevices(data_.pss4c, leaf, system.pss4c, device);
      copyDevices(data_.pss5c, leaf, system.pss5c, device);
      copyDevices(data_.pss6c, leaf, system.pss6c, device);
      copyDevices(data_.pss7c, leaf, system.pss7c, device);
      copyDevices(data_.psssb, leaf, system.psssb, device);
      copyDevices(data_.psssh, leaf, system.psssh, device);
      copyDevices(data_.ptist1, leaf, system.ptist1, device);
      copyDevices(data_.ptist3, leaf, system.ptist3, device);
      copyDevices(data_.scl1c, leaf, system.scl1c, device);
      copyDevices(data_.scl2c, leaf, system.scl2c, device);
      copyDevices(data_.st2cut, leaf, system.st2cut, device);
      copyDevices(data_.stab1, leaf, system.stab1, device);
      copyDevices(data_.stab2a, leaf, system.stab2a, device);
      copyDevices(data_.stab3, leaf, system.stab3, device);
      copyDevices(data_.stab4, leaf, system.stab4, device);
      copyDevices(data_.stbsvc, leaf, system.stbsvc, device);
      copyDevices(data_.uel1, leaf, system.uel1, device);
      copyDevices(data_.uel2, leaf, system.uel2, device);
      copyDevices(data_.uel2c, leaf, system.uel2c, device);
      copyDevices(data_.wsccst, leaf, system.wsccst, device);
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
