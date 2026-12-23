#pragma once

#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/Bus/BusDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json          = nlohmann::json;
    using Log           = ::GridKit::Utilities::Logger;
    using MonitorFormat = ::GridKit::Model::VariableMonitorFormat;

    template <typename RealT, typename IdxT>
    void parseSystemContents(const json& j, SystemModelData<RealT, IdxT>& sm);

    /// JSON parser function implementation for the `SystemModelData` type
    ///
    /// See the `README.md` in `GridKit/Model/PhasorDynamics` for more information
    template <typename RealT = double, typename IdxT = size_t>
    void from_json(const json& j, SystemModelData<RealT, IdxT>& sm)
    {
      auto enum_parse = []<typename EnumT, typename KeyT>(EnumT, KeyT&& key)
      {
        return magic_enum::enum_cast<EnumT>(key, magic_enum::case_insensitive);
      };

      auto header = j.at("header");

      if (header.contains("format_version"))
      {
        header.at("format_version").get_to(sm.format_version);
      }

      if (header.contains("format_revision"))
      {
        header.at("format_revision").get_to(sm.format_revision);
      }

      header.at("case_name").get_to(sm.case_name);

      if (header.contains("case_date_time"))
      {
        header.at("case_date_time").get_to(sm.case_date_time);
      }

      header.at("case_description").get_to(sm.case_description);
      header.at("case_comments").get_to(sm.case_comments);

      const auto& params = j.at("params");
      params.at("freq_base").get_to(sm.freq_base);
      params.at("va_base").get_to(sm.va_base);

      // TODO: REMOVE. Case files should not configure output; the solver file
      // sets it with `output_file` and `output_layout`.
      if (j.contains("monitors"))
      {
        for (auto&& raw_mon : j.at("monitors"))
        {
          auto file_name = raw_mon.value("file_name", std::string{});
          auto fmt_str   = raw_mon.at("format").get<std::string>();
          auto format    = enum_parse(MonitorFormat{}, fmt_str);
          auto delim     = raw_mon.value("delim", std::string(","));
          if (format.has_value())
          {
            sm.monitor_sink.emplace_back(format.value(), file_name, delim);
          }
          else
          {
            Log::error() << "\n\tInvalid monitor format: \"" << fmt_str << "\"."
                         << "\n\tSee the \"monitors\" list in your JSON file."
                         << std::endl;
          }
        }
      }

      parseSystemContents(j, sm);
    }

    /// Parse buses, signals, devices and subsystems of a system or subsystem
    template <typename RealT, typename IdxT>
    void parseSystemContents(const json& j, SystemModelData<RealT, IdxT>& sm)
    {
      /// Gets all electrical buses
      j.at("buses").get_to(sm.bus);

      /// Gets all signal nodes (allows for systems without signals)
      if (j.contains("signals"))
      {
        j.at("signals").get_to(sm.signal);
      }

      /// Gets all components
      for (auto& raw_component : j.at("devices"))
      {
        auto kind = raw_component.at("class").get<std::string>();
        if (kind == "Branch")
        {
          typename SystemModelData<RealT, IdxT>::BranchDataT branch;
          raw_component.get_to(branch);
          sm.branch.push_back(branch);
        }
        else if (kind == "Genrou")
        {
          typename SystemModelData<RealT, IdxT>::GenrouDataT genrou;
          raw_component.get_to(genrou);
          sm.genrou.push_back(genrou);
        }
        else if (kind == "Gensal")
        {
          typename SystemModelData<RealT, IdxT>::GensalDataT gensal;
          raw_component.get_to(gensal);
          sm.gensal.push_back(gensal);
        }
        else if (kind == "GenClassical")
        {
          typename SystemModelData<RealT, IdxT>::GenClassicalDataT gen_classical;
          raw_component.get_to(gen_classical);
          sm.genclassical.push_back(gen_classical);
        }
        else if (kind == "GenPwTwoAxis")
        {
          typename SystemModelData<RealT, IdxT>::GenPwTwoAxisDataT genpwtwoaxis;
          raw_component.get_to(genpwtwoaxis);
          sm.genpwtwoaxis.push_back(genpwtwoaxis);
        }
        else if (kind == "Genroe")
        {
          typename SystemModelData<RealT, IdxT>::GenroeDataT genroe;
          raw_component.get_to(genroe);
          sm.genroe.push_back(genroe);
        }
        else if (kind == "Gensae")
        {
          typename SystemModelData<RealT, IdxT>::GensaeDataT gensae;
          raw_component.get_to(gensae);
          sm.gensae.push_back(gensae);
        }
        else if (kind == "Gentpf")
        {
          typename SystemModelData<RealT, IdxT>::GentpfDataT gentpf;
          raw_component.get_to(gentpf);
          sm.gentpf.push_back(gentpf);
        }
        else if (kind == "Gentpj")
        {
          typename SystemModelData<RealT, IdxT>::GentpjDataT gentpj;
          raw_component.get_to(gentpj);
          sm.gentpj.push_back(gentpj);
        }
        else if (kind == "LoadZ")
        {
          typename SystemModelData<RealT, IdxT>::LoadZDataT loadz;
          raw_component.get_to(loadz);
          sm.loadz.push_back(loadz);
        }
        else if (kind == "LoadZIP")
        {
          typename SystemModelData<RealT, IdxT>::LoadZIPDataT loadzip;
          raw_component.get_to(loadzip);
          sm.loadzip.push_back(loadzip);
        }
        else if (kind == "Cim5")
        {
          typename SystemModelData<RealT, IdxT>::Cim5DataT cim5;
          raw_component.get_to(cim5);
          sm.cim5.push_back(cim5);
        }
        else if (kind == "Extl")
        {
          typename SystemModelData<RealT, IdxT>::ExtlDataT extl;
          raw_component.get_to(extl);
          sm.extl.push_back(extl);
        }
        else if (kind == "Ieel")
        {
          typename SystemModelData<RealT, IdxT>::IeelDataT ieel;
          raw_component.get_to(ieel);
          sm.ieel.push_back(ieel);
        }
        else if (kind == "Regca")
        {
          typename SystemModelData<RealT, IdxT>::RegcaDataT regca;
          raw_component.get_to(regca);
          sm.regca.push_back(regca);
        }
        else if (kind == "Cstatt")
        {
          typename SystemModelData<RealT, IdxT>::CstattDataT cstatt;
          raw_component.get_to(cstatt);
          sm.cstatt.push_back(cstatt);
        }
        else if (kind == "Regcc")
        {
          typename SystemModelData<RealT, IdxT>::RegccDataT regcc;
          raw_component.get_to(regcc);
          sm.regcc.push_back(regcc);
        }
        else if (kind == "Regfma1")
        {
          typename SystemModelData<RealT, IdxT>::Regfma1DataT regfma1;
          raw_component.get_to(regfma1);
          sm.regfma1.push_back(regfma1);
        }
        else if (kind == "Svcwsc")
        {
          typename SystemModelData<RealT, IdxT>::SvcwscDataT svcwsc;
          raw_component.get_to(svcwsc);
          sm.svcwsc.push_back(svcwsc);
        }
        else if (kind == "Wt4g1")
        {
          typename SystemModelData<RealT, IdxT>::Wt4g1DataT wt4g1;
          raw_component.get_to(wt4g1);
          sm.wt4g1.push_back(wt4g1);
        }
        else if (kind == "Reecb")
        {
          typename SystemModelData<RealT, IdxT>::ReecbDataT reecb;
          raw_component.get_to(reecb);
          sm.reecb.push_back(reecb);
        }
        else if (kind == "Wtgta")
        {
          typename SystemModelData<RealT, IdxT>::WtgtaDataT wtgta;
          raw_component.get_to(wtgta);
          sm.wtgta.push_back(wtgta);
        }
        else if (kind == "Wtgara")
        {
          typename SystemModelData<RealT, IdxT>::WtgaraDataT wtgara;
          raw_component.get_to(wtgara);
          sm.wtgara.push_back(wtgara);
        }
        else if (kind == "Wtgtrqa")
        {
          typename SystemModelData<RealT, IdxT>::WtgtrqaDataT wtgtrqa;
          raw_component.get_to(wtgtrqa);
          sm.wtgtrqa.push_back(wtgtrqa);
        }
        else if (kind == "Wtgpta")
        {
          typename SystemModelData<RealT, IdxT>::WtgptaDataT wtgpta;
          raw_component.get_to(wtgpta);
          sm.wtgpta.push_back(wtgpta);
        }
        else if (kind == "Repca")
        {
          typename SystemModelData<RealT, IdxT>::RepcaDataT repca;
          raw_component.get_to(repca);
          sm.repca.push_back(repca);
        }
        else if (kind == "Tgov1")
        {
          typename SystemModelData<RealT, IdxT>::Tgov1DataT gov;
          raw_component.get_to(gov);
          sm.gov.push_back(gov);
        }
        else if (kind == "GastPti")
        {
          typename SystemModelData<RealT, IdxT>::GastPtiDataT gastpti;
          raw_component.get_to(gastpti);
          sm.gastpti.push_back(gastpti);
        }
        else if (kind == "Hygov")
        {
          typename SystemModelData<RealT, IdxT>::HygovDataT hygov;
          raw_component.get_to(hygov);
          sm.hygov.push_back(hygov);
        }
        else if (kind == "Hyg3")
        {
          typename SystemModelData<RealT, IdxT>::Hyg3DataT hyg3;
          raw_component.get_to(hyg3);
          sm.hyg3.push_back(hyg3);
        }
        else if (kind == "Hygovr")
        {
          typename SystemModelData<RealT, IdxT>::HygovrDataT hygovr;
          raw_component.get_to(hygovr);
          sm.hygovr.push_back(hygovr);
        }
        else if (kind == "Ieeeg3")
        {
          typename SystemModelData<RealT, IdxT>::Ieeeg3DataT ieeeg3;
          raw_component.get_to(ieeeg3);
          sm.ieeeg3.push_back(ieeeg3);
        }
        else if (kind == "Ieesgo")
        {
          typename SystemModelData<RealT, IdxT>::IeesgoDataT ieesgo;
          raw_component.get_to(ieesgo);
          sm.ieesgo.push_back(ieesgo);
        }
        else if (kind == "Isogov1")
        {
          typename SystemModelData<RealT, IdxT>::Isogov1DataT isogov1;
          raw_component.get_to(isogov1);
          sm.isogov1.push_back(isogov1);
        }
        else if (kind == "Pidgov")
        {
          typename SystemModelData<RealT, IdxT>::PidgovDataT pidgov;
          raw_component.get_to(pidgov);
          sm.pidgov.push_back(pidgov);
        }
        else if (kind == "Turczt")
        {
          typename SystemModelData<RealT, IdxT>::TurcztDataT turczt;
          raw_component.get_to(turczt);
          sm.turczt.push_back(turczt);
        }
        else if (kind == "Urgs3t")
        {
          typename SystemModelData<RealT, IdxT>::Urgs3tDataT urgs3t;
          raw_component.get_to(urgs3t);
          sm.urgs3t.push_back(urgs3t);
        }
        else if (kind == "W2301")
        {
          typename SystemModelData<RealT, IdxT>::W2301DataT w2301;
          raw_component.get_to(w2301);
          sm.w2301.push_back(w2301);
        }
        else if (kind == "Wpidhy")
        {
          typename SystemModelData<RealT, IdxT>::WpidhyDataT wpidhy;
          raw_component.get_to(wpidhy);
          sm.wpidhy.push_back(wpidhy);
        }
        else if (kind == "Wsieg1")
        {
          typename SystemModelData<RealT, IdxT>::Wsieg1DataT wsieg1;
          raw_component.get_to(wsieg1);
          sm.wsieg1.push_back(wsieg1);
        }
        else if (kind == "Ieeet1")
        {
          typename SystemModelData<RealT, IdxT>::Ieeet1DataT exciter;
          raw_component.get_to(exciter);
          sm.exciter.push_back(exciter);
        }
        else if (kind == "Esdc1a")
        {
          typename SystemModelData<RealT, IdxT>::Esdc1aDataT exciter;
          raw_component.get_to(exciter);
          sm.esdc1a.push_back(exciter);
        }
        else if (kind == "SexsPti")
        {
          typename SystemModelData<RealT, IdxT>::SexsPtiDataT exciter;
          raw_component.get_to(exciter);
          sm.sexspti.push_back(exciter);
        }
        else if (kind == "Esac1a")
        {
          typename SystemModelData<RealT, IdxT>::Esac1aDataT esac1a;
          raw_component.get_to(esac1a);
          sm.esac1a.push_back(esac1a);
        }
        else if (kind == "Esac3a")
        {
          typename SystemModelData<RealT, IdxT>::Esac3aDataT esac3a;
          raw_component.get_to(esac3a);
          sm.esac3a.push_back(esac3a);
        }
        else if (kind == "Esac4a")
        {
          typename SystemModelData<RealT, IdxT>::Esac4aDataT esac4a;
          raw_component.get_to(esac4a);
          sm.esac4a.push_back(esac4a);
        }
        else if (kind == "Esac5a")
        {
          typename SystemModelData<RealT, IdxT>::Esac5aDataT esac5a;
          raw_component.get_to(esac5a);
          sm.esac5a.push_back(esac5a);
        }
        else if (kind == "Esac7b")
        {
          typename SystemModelData<RealT, IdxT>::Esac7bDataT esac7b;
          raw_component.get_to(esac7b);
          sm.esac7b.push_back(esac7b);
        }
        else if (kind == "Esac8b")
        {
          typename SystemModelData<RealT, IdxT>::Esac8bDataT esac8b;
          raw_component.get_to(esac8b);
          sm.esac8b.push_back(esac8b);
        }
        else if (kind == "Esdc4b")
        {
          typename SystemModelData<RealT, IdxT>::Esdc4bDataT esdc4b;
          raw_component.get_to(esdc4b);
          sm.esdc4b.push_back(esdc4b);
        }
        else if (kind == "Esst1a")
        {
          typename SystemModelData<RealT, IdxT>::Esst1aDataT esst1a;
          raw_component.get_to(esst1a);
          sm.esst1a.push_back(esst1a);
        }
        else if (kind == "Esst2a")
        {
          typename SystemModelData<RealT, IdxT>::Esst2aDataT esst2a;
          raw_component.get_to(esst2a);
          sm.esst2a.push_back(esst2a);
        }
        else if (kind == "Esst3a")
        {
          typename SystemModelData<RealT, IdxT>::Esst3aDataT esst3a;
          raw_component.get_to(esst3a);
          sm.esst3a.push_back(esst3a);
        }
        else if (kind == "Esst5b")
        {
          typename SystemModelData<RealT, IdxT>::Esst5bDataT esst5b;
          raw_component.get_to(esst5b);
          sm.esst5b.push_back(esst5b);
        }
        else if (kind == "Esst6b")
        {
          typename SystemModelData<RealT, IdxT>::Esst6bDataT esst6b;
          raw_component.get_to(esst6b);
          sm.esst6b.push_back(esst6b);
        }
        else if (kind == "Exeli")
        {
          typename SystemModelData<RealT, IdxT>::ExeliDataT exeli;
          raw_component.get_to(exeli);
          sm.exeli.push_back(exeli);
        }
        else if (kind == "Rexs")
        {
          typename SystemModelData<RealT, IdxT>::RexsDataT rexs;
          raw_component.get_to(rexs);
          sm.rexs.push_back(rexs);
        }
        else if (kind == "Texs")
        {
          typename SystemModelData<RealT, IdxT>::TexsDataT texs;
          raw_component.get_to(texs);
          sm.texs.push_back(texs);
        }
        else if (kind == "Ieeest")
        {
          typename SystemModelData<RealT, IdxT>::IeeestDataT stabilizer;
          raw_component.get_to(stabilizer);
          sm.stabilizer.push_back(stabilizer);
        }
        else if (kind == "Maxex2")
        {
          typename SystemModelData<RealT, IdxT>::Maxex2DataT maxex2;
          raw_component.get_to(maxex2);
          sm.maxex2.push_back(maxex2);
        }
        else if (kind == "Pss2a")
        {
          typename SystemModelData<RealT, IdxT>::Pss2aDataT pss2a;
          raw_component.get_to(pss2a);
          sm.pss2a.push_back(pss2a);
        }
        else if (kind == "Pss4b")
        {
          typename SystemModelData<RealT, IdxT>::Pss4bDataT pss4b;
          raw_component.get_to(pss4b);
          sm.pss4b.push_back(pss4b);
        }
        else if (kind == "St2cut")
        {
          typename SystemModelData<RealT, IdxT>::St2cutDataT st2cut;
          raw_component.get_to(st2cut);
          sm.st2cut.push_back(st2cut);
        }
        else if (kind == "Stab2a")
        {
          typename SystemModelData<RealT, IdxT>::Stab2aDataT stab2a;
          raw_component.get_to(stab2a);
          sm.stab2a.push_back(stab2a);
        }
        else if (kind == "Stab4")
        {
          typename SystemModelData<RealT, IdxT>::Stab4DataT stab4;
          raw_component.get_to(stab4);
          sm.stab4.push_back(stab4);
        }
        else if (kind == "Uel1")
        {
          typename SystemModelData<RealT, IdxT>::Uel1DataT uel1;
          raw_component.get_to(uel1);
          sm.uel1.push_back(uel1);
        }
        else if (kind == "ConstantSignalSource")
        {
          typename SystemModelData<RealT, IdxT>::ConstantSourceT source;
          raw_component.get_to(source);
          sm.constant_source.push_back(source);
        }
        else if (kind == "FunctionSignalSource")
        {
          typename SystemModelData<RealT, IdxT>::FunctionSourceT source;
          raw_component.get_to(source);
          sm.function_source.push_back(source);
        }
        else
        {
          Log::error() << "\n\tInvalid device class: \"" << kind << "\". "
                       << "\n\tSee the \"devices\" list in your JSON file."
                       << std::endl;
          throw std::runtime_error("JSON parser failed");
        }
      }

      /// Gets hierarchical subsystems, which use this system's bases
      if (j.contains("subsystems"))
      {
        if (!j.at("subsystems").empty() && !j.at("devices").empty())
        {
          Log::error() << "\n\tA system with subsystems may only contain buses and subsystems; "
                       << "move its devices into a subsystem.\n";
          throw std::runtime_error("JSON parser failed");
        }

        for (auto& raw_subsystem : j.at("subsystems"))
        {
          SystemModelData<RealT, IdxT> subsystem;
          subsystem.freq_base = sm.freq_base;
          subsystem.va_base   = sm.va_base;
          subsystem.level     = sm.level + 1;

          if (!raw_subsystem.contains("id") || !raw_subsystem.at("id").is_string()
              || raw_subsystem.at("id").template get<std::string>().empty())
          {
            Log::error() << "\n\tEach subsystem requires a non-empty string \"id\".\n";
            throw std::runtime_error("JSON parser failed");
          }
          raw_subsystem.at("id").get_to(subsystem.id);

          // The level is redundant here; it allows a flat layout later.
          if (!raw_subsystem.contains("level")
              || !raw_subsystem.at("level").is_number_integer()
              || raw_subsystem.at("level").get<long long>() != static_cast<long long>(subsystem.level))
          {
            Log::error() << "\n\tSubsystem \"" << subsystem.id << "\" requires \"level\": "
                         << subsystem.level << " (parent level + 1).\n";
            throw std::runtime_error("JSON parser failed");
          }

          parseSystemContents(raw_subsystem, subsystem);
          sm.subsystems.push_back(std::move(subsystem));
        }
      }
    }

    /// Set the initial values of the devices a state names, keyed by case device id
    template <typename DataT>
    void applyDeviceState(const json& devices, std::vector<DataT>& list)
    {
      using InitialValues = typename DataT::InitialValues;
      using RealT         = typename DataT::RealT;

      for (auto& data : list)
      {
        if (devices.contains(data.disambiguation_string))
        {
          for (const auto& entry : devices.at(data.disambiguation_string).items())
          {
            const auto key = Utilities::enum_cast<InitialValues>(entry.key());
            if (key.has_value())
            {
              if (entry.value().is_boolean())
              {
                data.initial_values[key.value()] = entry.value().template get<bool>();
              }
              else
              {
                data.initial_values[key.value()] = entry.value().template get<RealT>();
              }
            }
          }
        }
      }
    }

    /// Set every bus's initial voltage and supplied device values, with buses
    /// keyed by case bus number and devices by case device id
    template <typename RealT, typename IdxT>
    void applyState(const json& state, SystemModelData<RealT, IdxT>& sm)
    {
      const auto& buses = state.at("buses");
      for (auto& bus : sm.bus)
      {
        const auto& initial                      = buses.at(std::to_string(bus.bus_id));
        bus.initial_values[BusInitialValues::Vr] = initial.at("Vr").template get<RealT>();
        bus.initial_values[BusInitialValues::Vi] = initial.at("Vi").template get<RealT>();
      }

      const auto& devices = state.at("devices");
      applyDeviceState(devices, sm.branch);
      applyDeviceState(devices, sm.regca);
      applyDeviceState(devices, sm.cstatt);
      applyDeviceState(devices, sm.regcc);
      applyDeviceState(devices, sm.regfma1);
      applyDeviceState(devices, sm.svcwsc);
      applyDeviceState(devices, sm.wt4g1);
      applyDeviceState(devices, sm.reecb);
      applyDeviceState(devices, sm.wtgta);
      applyDeviceState(devices, sm.wtgara);
      applyDeviceState(devices, sm.wtgtrqa);
      applyDeviceState(devices, sm.wtgpta);
      applyDeviceState(devices, sm.repca);
      applyDeviceState(devices, sm.genrou);
      applyDeviceState(devices, sm.gensal);
      applyDeviceState(devices, sm.genclassical);
      applyDeviceState(devices, sm.genpwtwoaxis);
      applyDeviceState(devices, sm.genroe);
      applyDeviceState(devices, sm.gensae);
      applyDeviceState(devices, sm.gentpf);
      applyDeviceState(devices, sm.gentpj);
      applyDeviceState(devices, sm.loadz);
      applyDeviceState(devices, sm.loadzip);
      applyDeviceState(devices, sm.cim5);
      applyDeviceState(devices, sm.extl);
      applyDeviceState(devices, sm.ieel);
      applyDeviceState(devices, sm.gov);
      applyDeviceState(devices, sm.esdc1a);
      applyDeviceState(devices, sm.gastpti);
      applyDeviceState(devices, sm.hygov);
      applyDeviceState(devices, sm.hyg3);
      applyDeviceState(devices, sm.hygovr);
      applyDeviceState(devices, sm.ieeeg3);
      applyDeviceState(devices, sm.ieesgo);
      applyDeviceState(devices, sm.isogov1);
      applyDeviceState(devices, sm.pidgov);
      applyDeviceState(devices, sm.turczt);
      applyDeviceState(devices, sm.urgs3t);
      applyDeviceState(devices, sm.w2301);
      applyDeviceState(devices, sm.wpidhy);
      applyDeviceState(devices, sm.wsieg1);
      applyDeviceState(devices, sm.exciter);
      applyDeviceState(devices, sm.sexspti);
      applyDeviceState(devices, sm.esac1a);
      applyDeviceState(devices, sm.esac3a);
      applyDeviceState(devices, sm.esac4a);
      applyDeviceState(devices, sm.esac5a);
      applyDeviceState(devices, sm.esac7b);
      applyDeviceState(devices, sm.esac8b);
      applyDeviceState(devices, sm.esdc4b);
      applyDeviceState(devices, sm.esst1a);
      applyDeviceState(devices, sm.esst2a);
      applyDeviceState(devices, sm.esst3a);
      applyDeviceState(devices, sm.esst5b);
      applyDeviceState(devices, sm.esst6b);
      applyDeviceState(devices, sm.exeli);
      applyDeviceState(devices, sm.rexs);
      applyDeviceState(devices, sm.texs);
      applyDeviceState(devices, sm.stabilizer);
      applyDeviceState(devices, sm.maxex2);
      applyDeviceState(devices, sm.pss2a);
      applyDeviceState(devices, sm.pss4b);
      applyDeviceState(devices, sm.st2cut);
      applyDeviceState(devices, sm.stab2a);
      applyDeviceState(devices, sm.stab4);
      applyDeviceState(devices, sm.uel1);
      applyDeviceState(devices, sm.constant_source);
      applyDeviceState(devices, sm.function_source);

      for (auto& subsystem : sm.subsystems)
      {
        applyState(state, subsystem);
      }
    }
  } // namespace PhasorDynamics
} // namespace GridKit
