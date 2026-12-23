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
        else if (kind == "GenPwFluxDecay")
        {
          typename SystemModelData<RealT, IdxT>::GenPwFluxDecayDataT genpwfluxdecay;
          raw_component.get_to(genpwfluxdecay);
          sm.genpwfluxdecay.push_back(genpwfluxdecay);
        }
        else if (kind == "GenPwTwoAxis")
        {
          typename SystemModelData<RealT, IdxT>::GenPwTwoAxisDataT genpwtwoaxis;
          raw_component.get_to(genpwtwoaxis);
          sm.genpwtwoaxis.push_back(genpwtwoaxis);
        }
        else if (kind == "Genqec")
        {
          typename SystemModelData<RealT, IdxT>::GenqecDataT genqec;
          raw_component.get_to(genqec);
          sm.genqec.push_back(genqec);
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
        else if (kind == "Gentra")
        {
          typename SystemModelData<RealT, IdxT>::GentraDataT gentra;
          raw_component.get_to(gentra);
          sm.gentra.push_back(gentra);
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
        else if (kind == "Dlight")
        {
          typename SystemModelData<RealT, IdxT>::DlightDataT dlight;
          raw_component.get_to(dlight);
          sm.dlight.push_back(dlight);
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
        else if (kind == "Ldfr")
        {
          typename SystemModelData<RealT, IdxT>::LdfrDataT ldfr;
          raw_component.get_to(ldfr);
          sm.ldfr.push_back(ldfr);
        }
        else if (kind == "Wscc")
        {
          typename SystemModelData<RealT, IdxT>::WsccDataT wscc;
          raw_component.get_to(wscc);
          sm.wscc.push_back(wscc);
        }
        else if (kind == "Regca")
        {
          typename SystemModelData<RealT, IdxT>::RegcaDataT regca;
          raw_component.get_to(regca);
          sm.regca.push_back(regca);
        }
        else if (kind == "Cbest")
        {
          typename SystemModelData<RealT, IdxT>::CbestDataT cbest;
          raw_component.get_to(cbest);
          sm.cbest.push_back(cbest);
        }
        else if (kind == "Cimtr3")
        {
          typename SystemModelData<RealT, IdxT>::Cimtr3DataT cimtr3;
          raw_component.get_to(cimtr3);
          sm.cimtr3.push_back(cimtr3);
        }
        else if (kind == "Cstatt")
        {
          typename SystemModelData<RealT, IdxT>::CstattDataT cstatt;
          raw_component.get_to(cstatt);
          sm.cstatt.push_back(cstatt);
        }
        else if (kind == "Csvgn1")
        {
          typename SystemModelData<RealT, IdxT>::Csvgn1DataT csvgn1;
          raw_component.get_to(csvgn1);
          sm.csvgn1.push_back(csvgn1);
        }
        else if (kind == "Pv1g")
        {
          typename SystemModelData<RealT, IdxT>::Pv1gDataT pv1g;
          raw_component.get_to(pv1g);
          sm.pv1g.push_back(pv1g);
        }
        else if (kind == "Pvd1")
        {
          typename SystemModelData<RealT, IdxT>::Pvd1DataT pvd1;
          raw_component.get_to(pvd1);
          sm.pvd1.push_back(pvd1);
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
        else if (kind == "Regfmb1")
        {
          typename SystemModelData<RealT, IdxT>::Regfmb1DataT regfmb1;
          raw_component.get_to(regfmb1);
          sm.regfmb1.push_back(regfmb1);
        }
        else if (kind == "Svcwsc")
        {
          typename SystemModelData<RealT, IdxT>::SvcwscDataT svcwsc;
          raw_component.get_to(svcwsc);
          sm.svcwsc.push_back(svcwsc);
        }
        else if (kind == "Wt2g1")
        {
          typename SystemModelData<RealT, IdxT>::Wt2g1DataT wt2g1;
          raw_component.get_to(wt2g1);
          sm.wt2g1.push_back(wt2g1);
        }
        else if (kind == "Wt3g1")
        {
          typename SystemModelData<RealT, IdxT>::Wt3g1DataT wt3g1;
          raw_component.get_to(wt3g1);
          sm.wt3g1.push_back(wt3g1);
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
        else if (kind == "Wt2e1")
        {
          typename SystemModelData<RealT, IdxT>::Wt2e1DataT wt2e1;
          raw_component.get_to(wt2e1);
          sm.wt2e1.push_back(wt2e1);
        }
        else if (kind == "Wt12t1")
        {
          typename SystemModelData<RealT, IdxT>::Wt12t1DataT wt12t1;
          raw_component.get_to(wt12t1);
          sm.wt12t1.push_back(wt12t1);
        }
        else if (kind == "Wt12a1")
        {
          typename SystemModelData<RealT, IdxT>::Wt12a1DataT wt12a1;
          raw_component.get_to(wt12a1);
          sm.wt12a1.push_back(wt12a1);
        }
        else if (kind == "Wt3e1")
        {
          typename SystemModelData<RealT, IdxT>::Wt3e1DataT wt3e1;
          raw_component.get_to(wt3e1);
          sm.wt3e1.push_back(wt3e1);
        }
        else if (kind == "Wt3t1")
        {
          typename SystemModelData<RealT, IdxT>::Wt3t1DataT wt3t1;
          raw_component.get_to(wt3t1);
          sm.wt3t1.push_back(wt3t1);
        }
        else if (kind == "Wt3p1")
        {
          typename SystemModelData<RealT, IdxT>::Wt3p1DataT wt3p1;
          raw_component.get_to(wt3p1);
          sm.wt3p1.push_back(wt3p1);
        }
        else if (kind == "Pv1e")
        {
          typename SystemModelData<RealT, IdxT>::Pv1eDataT pv1e;
          raw_component.get_to(pv1e);
          sm.pv1e.push_back(pv1e);
        }
        else if (kind == "Reecc")
        {
          typename SystemModelData<RealT, IdxT>::ReeccDataT reecc;
          raw_component.get_to(reecc);
          sm.reecc.push_back(reecc);
        }
        else if (kind == "Wt4e1")
        {
          typename SystemModelData<RealT, IdxT>::Wt4e1DataT wt4e1;
          raw_component.get_to(wt4e1);
          sm.wt4e1.push_back(wt4e1);
        }
        else if (kind == "Repca")
        {
          typename SystemModelData<RealT, IdxT>::RepcaDataT repca;
          raw_component.get_to(repca);
          sm.repca.push_back(repca);
        }
        else if (kind == "Lcfb1")
        {
          typename SystemModelData<RealT, IdxT>::Lcfb1DataT lcfb1;
          raw_component.get_to(lcfb1);
          sm.lcfb1.push_back(lcfb1);
        }
        else if (kind == "Var2")
        {
          typename SystemModelData<RealT, IdxT>::Var2DataT var2;
          raw_component.get_to(var2);
          sm.var2.push_back(var2);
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
        else if (kind == "Gastge")
        {
          typename SystemModelData<RealT, IdxT>::GastgeDataT gastge;
          raw_component.get_to(gastge);
          sm.gastge.push_back(gastge);
        }
        else if (kind == "Gpwscc")
        {
          typename SystemModelData<RealT, IdxT>::GpwsccDataT gpwscc;
          raw_component.get_to(gpwscc);
          sm.gpwscc.push_back(gpwscc);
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
        else if (kind == "Ucbgt")
        {
          typename SystemModelData<RealT, IdxT>::UcbgtDataT ucbgt;
          raw_component.get_to(ucbgt);
          sm.ucbgt.push_back(ucbgt);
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
        else if (kind == "Wehgov")
        {
          typename SystemModelData<RealT, IdxT>::WehgovDataT wehgov;
          raw_component.get_to(wehgov);
          sm.wehgov.push_back(wehgov);
        }
        else if (kind == "Wpidhy")
        {
          typename SystemModelData<RealT, IdxT>::WpidhyDataT wpidhy;
          raw_component.get_to(wpidhy);
          sm.wpidhy.push_back(wpidhy);
        }
        else if (kind == "Wshydd")
        {
          typename SystemModelData<RealT, IdxT>::WshyddDataT wshydd;
          raw_component.get_to(wshydd);
          sm.wshydd.push_back(wshydd);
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
        else if (kind == "Emac1t")
        {
          typename SystemModelData<RealT, IdxT>::Emac1tDataT emac1t;
          raw_component.get_to(emac1t);
          sm.emac1t.push_back(emac1t);
        }
        else if (kind == "Esac1a")
        {
          typename SystemModelData<RealT, IdxT>::Esac1aDataT esac1a;
          raw_component.get_to(esac1a);
          sm.esac1a.push_back(esac1a);
        }
        else if (kind == "Esac2a")
        {
          typename SystemModelData<RealT, IdxT>::Esac2aDataT esac2a;
          raw_component.get_to(esac2a);
          sm.esac2a.push_back(esac2a);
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
        else if (kind == "Esdc3a")
        {
          typename SystemModelData<RealT, IdxT>::Esdc3aDataT esdc3a;
          raw_component.get_to(esdc3a);
          sm.esdc3a.push_back(esdc3a);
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
        else if (kind == "Esst7b")
        {
          typename SystemModelData<RealT, IdxT>::Esst7bDataT esst7b;
          raw_component.get_to(esst7b);
          sm.esst7b.push_back(esst7b);
        }
        else if (kind == "Ex2000")
        {
          typename SystemModelData<RealT, IdxT>::Ex2000DataT ex2000;
          raw_component.get_to(ex2000);
          sm.ex2000.push_back(ex2000);
        }
        else if (kind == "Exbas")
        {
          typename SystemModelData<RealT, IdxT>::ExbasDataT exbas;
          raw_component.get_to(exbas);
          sm.exbas.push_back(exbas);
        }
        else if (kind == "Exbbc")
        {
          typename SystemModelData<RealT, IdxT>::ExbbcDataT exbbc;
          raw_component.get_to(exbbc);
          sm.exbbc.push_back(exbbc);
        }
        else if (kind == "Exeli")
        {
          typename SystemModelData<RealT, IdxT>::ExeliDataT exeli;
          raw_component.get_to(exeli);
          sm.exeli.push_back(exeli);
        }
        else if (kind == "Exst2")
        {
          typename SystemModelData<RealT, IdxT>::Exst2DataT exst2;
          raw_component.get_to(exst2);
          sm.exst2.push_back(exst2);
        }
        else if (kind == "Exst3")
        {
          typename SystemModelData<RealT, IdxT>::Exst3DataT exst3;
          raw_component.get_to(exst3);
          sm.exst3.push_back(exst3);
        }
        else if (kind == "Ieeet3")
        {
          typename SystemModelData<RealT, IdxT>::Ieeet3DataT ieeet3;
          raw_component.get_to(ieeet3);
          sm.ieeet3.push_back(ieeet3);
        }
        else if (kind == "Ivoex")
        {
          typename SystemModelData<RealT, IdxT>::IvoexDataT ivoex;
          raw_component.get_to(ivoex);
          sm.ivoex.push_back(ivoex);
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
        else if (kind == "Urst5t")
        {
          typename SystemModelData<RealT, IdxT>::Urst5tDataT urst5t;
          raw_component.get_to(urst5t);
          sm.urst5t.push_back(urst5t);
        }
        else if (kind == "Ieeest")
        {
          typename SystemModelData<RealT, IdxT>::IeeestDataT stabilizer;
          raw_component.get_to(stabilizer);
          sm.stabilizer.push_back(stabilizer);
        }
        else if (kind == "Iee2st")
        {
          typename SystemModelData<RealT, IdxT>::Iee2stDataT iee2st;
          raw_component.get_to(iee2st);
          sm.iee2st.push_back(iee2st);
        }
        else if (kind == "Maxex2")
        {
          typename SystemModelData<RealT, IdxT>::Maxex2DataT maxex2;
          raw_component.get_to(maxex2);
          sm.maxex2.push_back(maxex2);
        }
        else if (kind == "Mnlex1")
        {
          typename SystemModelData<RealT, IdxT>::Mnlex1DataT mnlex1;
          raw_component.get_to(mnlex1);
          sm.mnlex1.push_back(mnlex1);
        }
        else if (kind == "Oel3c")
        {
          typename SystemModelData<RealT, IdxT>::Oel3cDataT oel3c;
          raw_component.get_to(oel3c);
          sm.oel3c.push_back(oel3c);
        }
        else if (kind == "Pss2a")
        {
          typename SystemModelData<RealT, IdxT>::Pss2aDataT pss2a;
          raw_component.get_to(pss2a);
          sm.pss2a.push_back(pss2a);
        }
        else if (kind == "Pss3b")
        {
          typename SystemModelData<RealT, IdxT>::Pss3bDataT pss3b;
          raw_component.get_to(pss3b);
          sm.pss3b.push_back(pss3b);
        }
        else if (kind == "Pss4b")
        {
          typename SystemModelData<RealT, IdxT>::Pss4bDataT pss4b;
          raw_component.get_to(pss4b);
          sm.pss4b.push_back(pss4b);
        }
        else if (kind == "Pss5c")
        {
          typename SystemModelData<RealT, IdxT>::Pss5cDataT pss5c;
          raw_component.get_to(pss5c);
          sm.pss5c.push_back(pss5c);
        }
        else if (kind == "Psssh")
        {
          typename SystemModelData<RealT, IdxT>::PssshDataT psssh;
          raw_component.get_to(psssh);
          sm.psssh.push_back(psssh);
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
        else if (kind == "Stbsvc")
        {
          typename SystemModelData<RealT, IdxT>::StbsvcDataT stbsvc;
          raw_component.get_to(stbsvc);
          sm.stbsvc.push_back(stbsvc);
        }
        else if (kind == "Uel1")
        {
          typename SystemModelData<RealT, IdxT>::Uel1DataT uel1;
          raw_component.get_to(uel1);
          sm.uel1.push_back(uel1);
        }
        else if (kind == "Uel2")
        {
          typename SystemModelData<RealT, IdxT>::Uel2DataT uel2;
          raw_component.get_to(uel2);
          sm.uel2.push_back(uel2);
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
      applyDeviceState(devices, sm.cbest);
      applyDeviceState(devices, sm.cimtr3);
      applyDeviceState(devices, sm.cstatt);
      applyDeviceState(devices, sm.csvgn1);
      applyDeviceState(devices, sm.pv1g);
      applyDeviceState(devices, sm.pvd1);
      applyDeviceState(devices, sm.regcc);
      applyDeviceState(devices, sm.regfma1);
      applyDeviceState(devices, sm.regfmb1);
      applyDeviceState(devices, sm.svcwsc);
      applyDeviceState(devices, sm.wt2g1);
      applyDeviceState(devices, sm.wt3g1);
      applyDeviceState(devices, sm.wt4g1);
      applyDeviceState(devices, sm.reecb);
      applyDeviceState(devices, sm.wtgta);
      applyDeviceState(devices, sm.wtgara);
      applyDeviceState(devices, sm.wtgtrqa);
      applyDeviceState(devices, sm.wtgpta);
      applyDeviceState(devices, sm.wt2e1);
      applyDeviceState(devices, sm.wt12t1);
      applyDeviceState(devices, sm.wt12a1);
      applyDeviceState(devices, sm.wt3e1);
      applyDeviceState(devices, sm.wt3t1);
      applyDeviceState(devices, sm.wt3p1);
      applyDeviceState(devices, sm.pv1e);
      applyDeviceState(devices, sm.reecc);
      applyDeviceState(devices, sm.wt4e1);
      applyDeviceState(devices, sm.repca);
      applyDeviceState(devices, sm.lcfb1);
      applyDeviceState(devices, sm.var2);
      applyDeviceState(devices, sm.genrou);
      applyDeviceState(devices, sm.gensal);
      applyDeviceState(devices, sm.genclassical);
      applyDeviceState(devices, sm.genpwfluxdecay);
      applyDeviceState(devices, sm.genpwtwoaxis);
      applyDeviceState(devices, sm.genqec);
      applyDeviceState(devices, sm.genroe);
      applyDeviceState(devices, sm.gensae);
      applyDeviceState(devices, sm.gentpf);
      applyDeviceState(devices, sm.gentpj);
      applyDeviceState(devices, sm.gentra);
      applyDeviceState(devices, sm.loadz);
      applyDeviceState(devices, sm.loadzip);
      applyDeviceState(devices, sm.cim5);
      applyDeviceState(devices, sm.dlight);
      applyDeviceState(devices, sm.extl);
      applyDeviceState(devices, sm.ieel);
      applyDeviceState(devices, sm.ldfr);
      applyDeviceState(devices, sm.wscc);
      applyDeviceState(devices, sm.gov);
      applyDeviceState(devices, sm.esdc1a);
      applyDeviceState(devices, sm.gastpti);
      applyDeviceState(devices, sm.hygov);
      applyDeviceState(devices, sm.gastge);
      applyDeviceState(devices, sm.gpwscc);
      applyDeviceState(devices, sm.hyg3);
      applyDeviceState(devices, sm.hygovr);
      applyDeviceState(devices, sm.ieeeg3);
      applyDeviceState(devices, sm.ieesgo);
      applyDeviceState(devices, sm.isogov1);
      applyDeviceState(devices, sm.pidgov);
      applyDeviceState(devices, sm.turczt);
      applyDeviceState(devices, sm.ucbgt);
      applyDeviceState(devices, sm.urgs3t);
      applyDeviceState(devices, sm.w2301);
      applyDeviceState(devices, sm.wehgov);
      applyDeviceState(devices, sm.wpidhy);
      applyDeviceState(devices, sm.wshydd);
      applyDeviceState(devices, sm.wsieg1);
      applyDeviceState(devices, sm.exciter);
      applyDeviceState(devices, sm.sexspti);
      applyDeviceState(devices, sm.emac1t);
      applyDeviceState(devices, sm.esac1a);
      applyDeviceState(devices, sm.esac2a);
      applyDeviceState(devices, sm.esac3a);
      applyDeviceState(devices, sm.esac4a);
      applyDeviceState(devices, sm.esac5a);
      applyDeviceState(devices, sm.esac7b);
      applyDeviceState(devices, sm.esac8b);
      applyDeviceState(devices, sm.esdc3a);
      applyDeviceState(devices, sm.esdc4b);
      applyDeviceState(devices, sm.esst1a);
      applyDeviceState(devices, sm.esst2a);
      applyDeviceState(devices, sm.esst3a);
      applyDeviceState(devices, sm.esst5b);
      applyDeviceState(devices, sm.esst6b);
      applyDeviceState(devices, sm.esst7b);
      applyDeviceState(devices, sm.ex2000);
      applyDeviceState(devices, sm.exbas);
      applyDeviceState(devices, sm.exbbc);
      applyDeviceState(devices, sm.exeli);
      applyDeviceState(devices, sm.exst2);
      applyDeviceState(devices, sm.exst3);
      applyDeviceState(devices, sm.ieeet3);
      applyDeviceState(devices, sm.ivoex);
      applyDeviceState(devices, sm.rexs);
      applyDeviceState(devices, sm.texs);
      applyDeviceState(devices, sm.urst5t);
      applyDeviceState(devices, sm.stabilizer);
      applyDeviceState(devices, sm.iee2st);
      applyDeviceState(devices, sm.maxex2);
      applyDeviceState(devices, sm.mnlex1);
      applyDeviceState(devices, sm.oel3c);
      applyDeviceState(devices, sm.pss2a);
      applyDeviceState(devices, sm.pss3b);
      applyDeviceState(devices, sm.pss4b);
      applyDeviceState(devices, sm.pss5c);
      applyDeviceState(devices, sm.psssh);
      applyDeviceState(devices, sm.st2cut);
      applyDeviceState(devices, sm.stab2a);
      applyDeviceState(devices, sm.stab4);
      applyDeviceState(devices, sm.stbsvc);
      applyDeviceState(devices, sm.uel1);
      applyDeviceState(devices, sm.uel2);
      applyDeviceState(devices, sm.constant_source);
      applyDeviceState(devices, sm.function_source);

      for (auto& subsystem : sm.subsystems)
      {
        applyState(state, subsystem);
      }
    }
  } // namespace PhasorDynamics
} // namespace GridKit
