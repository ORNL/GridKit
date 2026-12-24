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
        else if (kind == "Genqej")
        {
          typename SystemModelData<RealT, IdxT>::GenqejDataT genqej;
          raw_component.get_to(genqej);
          sm.genqej.push_back(genqej);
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
        else if (kind == "Bpainductionmotori")
        {
          typename SystemModelData<RealT, IdxT>::BpainductionmotoriDataT bpainductionmotori;
          raw_component.get_to(bpainductionmotori);
          sm.bpainductionmotori.push_back(bpainductionmotori);
        }
        else if (kind == "Bpatypela")
        {
          typename SystemModelData<RealT, IdxT>::BpatypelaDataT bpatypela;
          raw_component.get_to(bpatypela);
          sm.bpatypela.push_back(bpatypela);
        }
        else if (kind == "Bpatypelb")
        {
          typename SystemModelData<RealT, IdxT>::BpatypelbDataT bpatypelb;
          raw_component.get_to(bpatypelb);
          sm.bpatypelb.push_back(bpatypelb);
        }
        else if (kind == "Cim5")
        {
          typename SystemModelData<RealT, IdxT>::Cim5DataT cim5;
          raw_component.get_to(cim5);
          sm.cim5.push_back(cim5);
        }
        else if (kind == "Cim5ptr")
        {
          typename SystemModelData<RealT, IdxT>::Cim5ptrDataT cim5ptr;
          raw_component.get_to(cim5ptr);
          sm.cim5ptr.push_back(cim5ptr);
        }
        else if (kind == "Cim6")
        {
          typename SystemModelData<RealT, IdxT>::Cim6DataT cim6;
          raw_component.get_to(cim6);
          sm.cim6.push_back(cim6);
        }
        else if (kind == "Cimtr2")
        {
          typename SystemModelData<RealT, IdxT>::Cimtr2DataT cimtr2;
          raw_component.get_to(cimtr2);
          sm.cimtr2.push_back(cimtr2);
        }
        else if (kind == "Cimw")
        {
          typename SystemModelData<RealT, IdxT>::CimwDataT cimw;
          raw_component.get_to(cimw);
          sm.cimw.push_back(cimw);
        }
        else if (kind == "Cmld")
        {
          typename SystemModelData<RealT, IdxT>::CmldDataT cmld;
          raw_component.get_to(cmld);
          sm.cmld.push_back(cmld);
        }
        else if (kind == "Cmpldw")
        {
          typename SystemModelData<RealT, IdxT>::CmpldwDataT cmpldw;
          raw_component.get_to(cmpldw);
          sm.cmpldw.push_back(cmpldw);
        }
        else if (kind == "Cmpldwnf")
        {
          typename SystemModelData<RealT, IdxT>::CmpldwnfDataT cmpldwnf;
          raw_component.get_to(cmpldwnf);
          sm.cmpldwnf.push_back(cmpldwnf);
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
        else if (kind == "Indmot1p")
        {
          typename SystemModelData<RealT, IdxT>::Indmot1pDataT indmot1p;
          raw_component.get_to(indmot1p);
          sm.indmot1p.push_back(indmot1p);
        }
        else if (kind == "Indmot1pptr")
        {
          typename SystemModelData<RealT, IdxT>::Indmot1pptrDataT indmot1pptr;
          raw_component.get_to(indmot1pptr);
          sm.indmot1pptr.push_back(indmot1pptr);
        }
        else if (kind == "Indmot3pa")
        {
          typename SystemModelData<RealT, IdxT>::Indmot3paDataT indmot3pa;
          raw_component.get_to(indmot3pa);
          sm.indmot3pa.push_back(indmot3pa);
        }
        else if (kind == "Ld1pac")
        {
          typename SystemModelData<RealT, IdxT>::Ld1pacDataT ld1pac;
          raw_component.get_to(ld1pac);
          sm.ld1pac.push_back(ld1pac);
        }
        else if (kind == "Ldelec")
        {
          typename SystemModelData<RealT, IdxT>::LdelecDataT ldelec;
          raw_component.get_to(ldelec);
          sm.ldelec.push_back(ldelec);
        }
        else if (kind == "Ldev1")
        {
          typename SystemModelData<RealT, IdxT>::Ldev1DataT ldev1;
          raw_component.get_to(ldev1);
          sm.ldev1.push_back(ldev1);
        }
        else if (kind == "Ldfr")
        {
          typename SystemModelData<RealT, IdxT>::LdfrDataT ldfr;
          raw_component.get_to(ldfr);
          sm.ldfr.push_back(ldfr);
        }
        else if (kind == "Ldvfda")
        {
          typename SystemModelData<RealT, IdxT>::LdvfdaDataT ldvfda;
          raw_component.get_to(ldvfda);
          sm.ldvfda.push_back(ldvfda);
        }
        else if (kind == "Motor1")
        {
          typename SystemModelData<RealT, IdxT>::Motor1DataT motor1;
          raw_component.get_to(motor1);
          sm.motor1.push_back(motor1);
        }
        else if (kind == "Motorc")
        {
          typename SystemModelData<RealT, IdxT>::MotorcDataT motorc;
          raw_component.get_to(motorc);
          sm.motorc.push_back(motorc);
        }
        else if (kind == "Motorcmp")
        {
          typename SystemModelData<RealT, IdxT>::MotorcmpDataT motorcmp;
          raw_component.get_to(motorcmp);
          sm.motorcmp.push_back(motorcmp);
        }
        else if (kind == "Motorw")
        {
          typename SystemModelData<RealT, IdxT>::MotorwDataT motorw;
          raw_component.get_to(motorw);
          sm.motorw.push_back(motorw);
        }
        else if (kind == "Motorx")
        {
          typename SystemModelData<RealT, IdxT>::MotorxDataT motorx;
          raw_component.get_to(motorx);
          sm.motorx.push_back(motorx);
        }
        else if (kind == "Perc1")
        {
          typename SystemModelData<RealT, IdxT>::Perc1DataT perc1;
          raw_component.get_to(perc1);
          sm.perc1.push_back(perc1);
        }
        else if (kind == "Perc2")
        {
          typename SystemModelData<RealT, IdxT>::Perc2DataT perc2;
          raw_component.get_to(perc2);
          sm.perc2.push_back(perc2);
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
        else if (kind == "Chsvct")
        {
          typename SystemModelData<RealT, IdxT>::ChsvctDataT chsvct;
          raw_component.get_to(chsvct);
          sm.chsvct.push_back(chsvct);
        }
        else if (kind == "Cimtr1")
        {
          typename SystemModelData<RealT, IdxT>::Cimtr1DataT cimtr1;
          raw_component.get_to(cimtr1);
          sm.cimtr1.push_back(cimtr1);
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
        else if (kind == "Csvgn3")
        {
          typename SystemModelData<RealT, IdxT>::Csvgn3DataT csvgn3;
          raw_component.get_to(csvgn3);
          sm.csvgn3.push_back(csvgn3);
        }
        else if (kind == "Csvgn5")
        {
          typename SystemModelData<RealT, IdxT>::Csvgn5DataT csvgn5;
          raw_component.get_to(csvgn5);
          sm.csvgn5.push_back(csvgn5);
        }
        else if (kind == "Csvgn6")
        {
          typename SystemModelData<RealT, IdxT>::Csvgn6DataT csvgn6;
          raw_component.get_to(csvgn6);
          sm.csvgn6.push_back(csvgn6);
        }
        else if (kind == "Dera")
        {
          typename SystemModelData<RealT, IdxT>::DeraDataT dera;
          raw_component.get_to(dera);
          sm.dera.push_back(dera);
        }
        else if (kind == "Dgpv")
        {
          typename SystemModelData<RealT, IdxT>::DgpvDataT dgpv;
          raw_component.get_to(dgpv);
          sm.dgpv.push_back(dgpv);
        }
        else if (kind == "Genind")
        {
          typename SystemModelData<RealT, IdxT>::GenindDataT genind;
          raw_component.get_to(genind);
          sm.genind.push_back(genind);
        }
        else if (kind == "Genwri")
        {
          typename SystemModelData<RealT, IdxT>::GenwriDataT genwri;
          raw_component.get_to(genwri);
          sm.genwri.push_back(genwri);
        }
        else if (kind == "Gewtg")
        {
          typename SystemModelData<RealT, IdxT>::GewtgDataT gewtg;
          raw_component.get_to(gewtg);
          sm.gewtg.push_back(gewtg);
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
        else if (kind == "Regcb")
        {
          typename SystemModelData<RealT, IdxT>::RegcbDataT regcb;
          raw_component.get_to(regcb);
          sm.regcb.push_back(regcb);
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
        else if (kind == "Regfmc1")
        {
          typename SystemModelData<RealT, IdxT>::Regfmc1DataT regfmc1;
          raw_component.get_to(regfmc1);
          sm.regfmc1.push_back(regfmc1);
        }
        else if (kind == "Stcon")
        {
          typename SystemModelData<RealT, IdxT>::StconDataT stcon;
          raw_component.get_to(stcon);
          sm.stcon.push_back(stcon);
        }
        else if (kind == "Svcwsc")
        {
          typename SystemModelData<RealT, IdxT>::SvcwscDataT svcwsc;
          raw_component.get_to(svcwsc);
          sm.svcwsc.push_back(svcwsc);
        }
        else if (kind == "Svsmo1")
        {
          typename SystemModelData<RealT, IdxT>::Svsmo1DataT svsmo1;
          raw_component.get_to(svsmo1);
          sm.svsmo1.push_back(svsmo1);
        }
        else if (kind == "Svsmo3")
        {
          typename SystemModelData<RealT, IdxT>::Svsmo3DataT svsmo3;
          raw_component.get_to(svsmo3);
          sm.svsmo3.push_back(svsmo3);
        }
        else if (kind == "Vhvdc1")
        {
          typename SystemModelData<RealT, IdxT>::Vhvdc1DataT vhvdc1;
          raw_component.get_to(vhvdc1);
          sm.vhvdc1.push_back(vhvdc1);
        }
        else if (kind == "Vhvdc2")
        {
          typename SystemModelData<RealT, IdxT>::Vhvdc2DataT vhvdc2;
          raw_component.get_to(vhvdc2);
          sm.vhvdc2.push_back(vhvdc2);
        }
        else if (kind == "Vscdct")
        {
          typename SystemModelData<RealT, IdxT>::VscdctDataT vscdct;
          raw_component.get_to(vscdct);
          sm.vscdct.push_back(vscdct);
        }
        else if (kind == "Vwscc")
        {
          typename SystemModelData<RealT, IdxT>::VwsccDataT vwscc;
          raw_component.get_to(vwscc);
          sm.vwscc.push_back(vwscc);
        }
        else if (kind == "Wt1g")
        {
          typename SystemModelData<RealT, IdxT>::Wt1gDataT wt1g;
          raw_component.get_to(wt1g);
          sm.wt1g.push_back(wt1g);
        }
        else if (kind == "Wt1g1")
        {
          typename SystemModelData<RealT, IdxT>::Wt1g1DataT wt1g1;
          raw_component.get_to(wt1g1);
          sm.wt1g1.push_back(wt1g1);
        }
        else if (kind == "Wt2g")
        {
          typename SystemModelData<RealT, IdxT>::Wt2gDataT wt2g;
          raw_component.get_to(wt2g);
          sm.wt2g.push_back(wt2g);
        }
        else if (kind == "Wt2g1")
        {
          typename SystemModelData<RealT, IdxT>::Wt2g1DataT wt2g1;
          raw_component.get_to(wt2g1);
          sm.wt2g1.push_back(wt2g1);
        }
        else if (kind == "Wt3g")
        {
          typename SystemModelData<RealT, IdxT>::Wt3gDataT wt3g;
          raw_component.get_to(wt3g);
          sm.wt3g.push_back(wt3g);
        }
        else if (kind == "Wt3g1")
        {
          typename SystemModelData<RealT, IdxT>::Wt3g1DataT wt3g1;
          raw_component.get_to(wt3g1);
          sm.wt3g1.push_back(wt3g1);
        }
        else if (kind == "Wt3g2")
        {
          typename SystemModelData<RealT, IdxT>::Wt3g2DataT wt3g2;
          raw_component.get_to(wt3g2);
          sm.wt3g2.push_back(wt3g2);
        }
        else if (kind == "Wt4g")
        {
          typename SystemModelData<RealT, IdxT>::Wt4gDataT wt4g;
          raw_component.get_to(wt4g);
          sm.wt4g.push_back(wt4g);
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
        else if (kind == "Wtdta1")
        {
          typename SystemModelData<RealT, IdxT>::Wtdta1DataT wtdta1;
          raw_component.get_to(wtdta1);
          sm.wtdta1.push_back(wtdta1);
        }
        else if (kind == "Wtgta")
        {
          typename SystemModelData<RealT, IdxT>::WtgtaDataT wtgta;
          raw_component.get_to(wtgta);
          sm.wtgta.push_back(wtgta);
        }
        else if (kind == "Wtgtb")
        {
          typename SystemModelData<RealT, IdxT>::WtgtbDataT wtgtb;
          raw_component.get_to(wtgtb);
          sm.wtgtb.push_back(wtgtb);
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
        else if (kind == "Wtgptb")
        {
          typename SystemModelData<RealT, IdxT>::WtgptbDataT wtgptb;
          raw_component.get_to(wtgptb);
          sm.wtgptb.push_back(wtgptb);
        }
        else if (kind == "Wt2e")
        {
          typename SystemModelData<RealT, IdxT>::Wt2eDataT wt2e;
          raw_component.get_to(wt2e);
          sm.wt2e.push_back(wt2e);
        }
        else if (kind == "Wt2e1")
        {
          typename SystemModelData<RealT, IdxT>::Wt2e1DataT wt2e1;
          raw_component.get_to(wt2e1);
          sm.wt2e1.push_back(wt2e1);
        }
        else if (kind == "Wt1t")
        {
          typename SystemModelData<RealT, IdxT>::Wt1tDataT wt1t;
          raw_component.get_to(wt1t);
          sm.wt1t.push_back(wt1t);
        }
        else if (kind == "Wt12t1")
        {
          typename SystemModelData<RealT, IdxT>::Wt12t1DataT wt12t1;
          raw_component.get_to(wt12t1);
          sm.wt12t1.push_back(wt12t1);
        }
        else if (kind == "Wt2p")
        {
          typename SystemModelData<RealT, IdxT>::Wt2pDataT wt2p;
          raw_component.get_to(wt2p);
          sm.wt2p.push_back(wt2p);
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
        else if (kind == "Wt4e")
        {
          typename SystemModelData<RealT, IdxT>::Wt4eDataT wt4e;
          raw_component.get_to(wt4e);
          sm.wt4e.push_back(wt4e);
        }
        else if (kind == "Wt4e1")
        {
          typename SystemModelData<RealT, IdxT>::Wt4e1DataT wt4e1;
          raw_component.get_to(wt4e1);
          sm.wt4e1.push_back(wt4e1);
        }
        else if (kind == "Exwtg1")
        {
          typename SystemModelData<RealT, IdxT>::Exwtg1DataT exwtg1;
          raw_component.get_to(exwtg1);
          sm.exwtg1.push_back(exwtg1);
        }
        else if (kind == "Exwtge")
        {
          typename SystemModelData<RealT, IdxT>::ExwtgeDataT exwtge;
          raw_component.get_to(exwtge);
          sm.exwtge.push_back(exwtge);
        }
        else if (kind == "Ewtgfc")
        {
          typename SystemModelData<RealT, IdxT>::EwtgfcDataT ewtgfc;
          raw_component.get_to(ewtgfc);
          sm.ewtgfc.push_back(ewtgfc);
        }
        else if (kind == "Wndtge")
        {
          typename SystemModelData<RealT, IdxT>::WndtgeDataT wndtge;
          raw_component.get_to(wndtge);
          sm.wndtge.push_back(wndtge);
        }
        else if (kind == "Wndtrb")
        {
          typename SystemModelData<RealT, IdxT>::WndtrbDataT wndtrb;
          raw_component.get_to(wndtrb);
          sm.wndtrb.push_back(wndtrb);
        }
        else if (kind == "Wt3t")
        {
          typename SystemModelData<RealT, IdxT>::Wt3tDataT wt3t;
          raw_component.get_to(wt3t);
          sm.wt3t.push_back(wt3t);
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
        else if (kind == "Wt4t")
        {
          typename SystemModelData<RealT, IdxT>::Wt4tDataT wt4t;
          raw_component.get_to(wt4t);
          sm.wt4t.push_back(wt4t);
        }
        else if (kind == "Pv1e")
        {
          typename SystemModelData<RealT, IdxT>::Pv1eDataT pv1e;
          raw_component.get_to(pv1e);
          sm.pv1e.push_back(pv1e);
        }
        else if (kind == "Reeca")
        {
          typename SystemModelData<RealT, IdxT>::ReecaDataT reeca;
          raw_component.get_to(reeca);
          sm.reeca.push_back(reeca);
        }
        else if (kind == "Reecc")
        {
          typename SystemModelData<RealT, IdxT>::ReeccDataT reecc;
          raw_component.get_to(reecc);
          sm.reecc.push_back(reecc);
        }
        else if (kind == "Reecd")
        {
          typename SystemModelData<RealT, IdxT>::ReecdDataT reecd;
          raw_component.get_to(reecd);
          sm.reecd.push_back(reecd);
        }
        else if (kind == "Reece")
        {
          typename SystemModelData<RealT, IdxT>::ReeceDataT reece;
          raw_component.get_to(reece);
          sm.reece.push_back(reece);
        }
        else if (kind == "Repca")
        {
          typename SystemModelData<RealT, IdxT>::RepcaDataT repca;
          raw_component.get_to(repca);
          sm.repca.push_back(repca);
        }
        else if (kind == "Wtgwgoa")
        {
          typename SystemModelData<RealT, IdxT>::WtgwgoaDataT wtgwgoa;
          raw_component.get_to(wtgwgoa);
          sm.wtgwgoa.push_back(wtgwgoa);
        }
        else if (kind == "Lcfb1")
        {
          typename SystemModelData<RealT, IdxT>::Lcfb1DataT lcfb1;
          raw_component.get_to(lcfb1);
          sm.lcfb1.push_back(lcfb1);
        }
        else if (kind == "Lcfb1pti")
        {
          typename SystemModelData<RealT, IdxT>::Lcfb1ptiDataT lcfb1pti;
          raw_component.get_to(lcfb1pti);
          sm.lcfb1pti.push_back(lcfb1pti);
        }
        else if (kind == "Pauxss1a")
        {
          typename SystemModelData<RealT, IdxT>::Pauxss1aDataT pauxss1a;
          raw_component.get_to(pauxss1a);
          sm.pauxss1a.push_back(pauxss1a);
        }
        else if (kind == "Pf1")
        {
          typename SystemModelData<RealT, IdxT>::Pf1DataT pf1;
          raw_component.get_to(pf1);
          sm.pf1.push_back(pf1);
        }
        else if (kind == "Pf2")
        {
          typename SystemModelData<RealT, IdxT>::Pf2DataT pf2;
          raw_component.get_to(pf2);
          sm.pf2.push_back(pf2);
        }
        else if (kind == "Repcb")
        {
          typename SystemModelData<RealT, IdxT>::RepcbDataT repcb;
          raw_component.get_to(repcb);
          sm.repcb.push_back(repcb);
        }
        else if (kind == "Repcc")
        {
          typename SystemModelData<RealT, IdxT>::RepccDataT repcc;
          raw_component.get_to(repcc);
          sm.repcc.push_back(repcc);
        }
        else if (kind == "Repcd")
        {
          typename SystemModelData<RealT, IdxT>::RepcdDataT repcd;
          raw_component.get_to(repcd);
          sm.repcd.push_back(repcd);
        }
        else if (kind == "Repcgfmc1")
        {
          typename SystemModelData<RealT, IdxT>::Repcgfmc1DataT repcgfmc1;
          raw_component.get_to(repcgfmc1);
          sm.repcgfmc1.push_back(repcgfmc1);
        }
        else if (kind == "Var1")
        {
          typename SystemModelData<RealT, IdxT>::Var1DataT var1;
          raw_component.get_to(var1);
          sm.var1.push_back(var1);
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
        else if (kind == "Bbgov1")
        {
          typename SystemModelData<RealT, IdxT>::Bbgov1DataT bbgov1;
          raw_component.get_to(bbgov1);
          sm.bbgov1.push_back(bbgov1);
        }
        else if (kind == "Bpagg")
        {
          typename SystemModelData<RealT, IdxT>::BpaggDataT bpagg;
          raw_component.get_to(bpagg);
          sm.bpagg.push_back(bpagg);
        }
        else if (kind == "Bpagh")
        {
          typename SystemModelData<RealT, IdxT>::BpaghDataT bpagh;
          raw_component.get_to(bpagh);
          sm.bpagh.push_back(bpagh);
        }
        else if (kind == "Bpagsta")
        {
          typename SystemModelData<RealT, IdxT>::BpagstaDataT bpagsta;
          raw_component.get_to(bpagsta);
          sm.bpagsta.push_back(bpagsta);
        }
        else if (kind == "Bpagstb")
        {
          typename SystemModelData<RealT, IdxT>::BpagstbDataT bpagstb;
          raw_component.get_to(bpagstb);
          sm.bpagstb.push_back(bpagstb);
        }
        else if (kind == "Bpagstc")
        {
          typename SystemModelData<RealT, IdxT>::BpagstcDataT bpagstc;
          raw_component.get_to(bpagstc);
          sm.bpagstc.push_back(bpagstc);
        }
        else if (kind == "Bpagwtw")
        {
          typename SystemModelData<RealT, IdxT>::BpagwtwDataT bpagwtw;
          raw_component.get_to(bpagwtw);
          sm.bpagwtw.push_back(bpagwtw);
        }
        else if (kind == "Ccbt1")
        {
          typename SystemModelData<RealT, IdxT>::Ccbt1DataT ccbt1;
          raw_component.get_to(ccbt1);
          sm.ccbt1.push_back(ccbt1);
        }
        else if (kind == "Crcmgv")
        {
          typename SystemModelData<RealT, IdxT>::CrcmgvDataT crcmgv;
          raw_component.get_to(crcmgv);
          sm.crcmgv.push_back(crcmgv);
        }
        else if (kind == "Degov")
        {
          typename SystemModelData<RealT, IdxT>::DegovDataT degov;
          raw_component.get_to(degov);
          sm.degov.push_back(degov);
        }
        else if (kind == "Degov1")
        {
          typename SystemModelData<RealT, IdxT>::Degov1DataT degov1;
          raw_component.get_to(degov1);
          sm.degov1.push_back(degov1);
        }
        else if (kind == "G2wscc")
        {
          typename SystemModelData<RealT, IdxT>::G2wsccDataT g2wscc;
          raw_component.get_to(g2wscc);
          sm.g2wscc.push_back(g2wscc);
        }
        else if (kind == "Gast2a")
        {
          typename SystemModelData<RealT, IdxT>::Gast2aDataT gast2a;
          raw_component.get_to(gast2a);
          sm.gast2a.push_back(gast2a);
        }
        else if (kind == "Gast2aair")
        {
          typename SystemModelData<RealT, IdxT>::Gast2aairDataT gast2aair;
          raw_component.get_to(gast2aair);
          sm.gast2aair.push_back(gast2aair);
        }
        else if (kind == "Gastd")
        {
          typename SystemModelData<RealT, IdxT>::GastdDataT gastd;
          raw_component.get_to(gastd);
          sm.gastd.push_back(gastd);
        }
        else if (kind == "Gastge")
        {
          typename SystemModelData<RealT, IdxT>::GastgeDataT gastge;
          raw_component.get_to(gastge);
          sm.gastge.push_back(gastge);
        }
        else if (kind == "Gastwd")
        {
          typename SystemModelData<RealT, IdxT>::GastwdDataT gastwd;
          raw_component.get_to(gastwd);
          sm.gastwd.push_back(gastwd);
        }
        else if (kind == "Gastwdair")
        {
          typename SystemModelData<RealT, IdxT>::GastwdairDataT gastwdair;
          raw_component.get_to(gastwdair);
          sm.gastwdair.push_back(gastwdair);
        }
        else if (kind == "Ggov1")
        {
          typename SystemModelData<RealT, IdxT>::Ggov1DataT ggov1;
          raw_component.get_to(ggov1);
          sm.ggov1.push_back(ggov1);
        }
        else if (kind == "Ggov2")
        {
          typename SystemModelData<RealT, IdxT>::Ggov2DataT ggov2;
          raw_component.get_to(ggov2);
          sm.ggov2.push_back(ggov2);
        }
        else if (kind == "Ggov3")
        {
          typename SystemModelData<RealT, IdxT>::Ggov3DataT ggov3;
          raw_component.get_to(ggov3);
          sm.ggov3.push_back(ggov3);
        }
        else if (kind == "Gpwscc")
        {
          typename SystemModelData<RealT, IdxT>::GpwsccDataT gpwscc;
          raw_component.get_to(gpwscc);
          sm.gpwscc.push_back(gpwscc);
        }
        else if (kind == "H6b")
        {
          typename SystemModelData<RealT, IdxT>::H6bDataT h6b;
          raw_component.get_to(h6b);
          sm.h6b.push_back(h6b);
        }
        else if (kind == "H6e")
        {
          typename SystemModelData<RealT, IdxT>::H6eDataT h6e;
          raw_component.get_to(h6e);
          sm.h6e.push_back(h6e);
        }
        else if (kind == "Hrsgsimple")
        {
          typename SystemModelData<RealT, IdxT>::HrsgsimpleDataT hrsgsimple;
          raw_component.get_to(hrsgsimple);
          sm.hrsgsimple.push_back(hrsgsimple);
        }
        else if (kind == "Hyg3")
        {
          typename SystemModelData<RealT, IdxT>::Hyg3DataT hyg3;
          raw_component.get_to(hyg3);
          sm.hyg3.push_back(hyg3);
        }
        else if (kind == "Hygov2")
        {
          typename SystemModelData<RealT, IdxT>::Hygov2DataT hygov2;
          raw_component.get_to(hygov2);
          sm.hygov2.push_back(hygov2);
        }
        else if (kind == "Hygov4")
        {
          typename SystemModelData<RealT, IdxT>::Hygov4DataT hygov4;
          raw_component.get_to(hygov4);
          sm.hygov4.push_back(hygov4);
        }
        else if (kind == "Hygovd")
        {
          typename SystemModelData<RealT, IdxT>::HygovdDataT hygovd;
          raw_component.get_to(hygovd);
          sm.hygovd.push_back(hygovd);
        }
        else if (kind == "Hygovr")
        {
          typename SystemModelData<RealT, IdxT>::HygovrDataT hygovr;
          raw_component.get_to(hygovr);
          sm.hygovr.push_back(hygovr);
        }
        else if (kind == "Ieeeg1")
        {
          typename SystemModelData<RealT, IdxT>::Ieeeg1DataT ieeeg1;
          raw_component.get_to(ieeeg1);
          sm.ieeeg1.push_back(ieeeg1);
        }
        else if (kind == "Ieeeg1pid")
        {
          typename SystemModelData<RealT, IdxT>::Ieeeg1pidDataT ieeeg1pid;
          raw_component.get_to(ieeeg1pid);
          sm.ieeeg1pid.push_back(ieeeg1pid);
        }
        else if (kind == "Ieeeg2")
        {
          typename SystemModelData<RealT, IdxT>::Ieeeg2DataT ieeeg2;
          raw_component.get_to(ieeeg2);
          sm.ieeeg2.push_back(ieeeg2);
        }
        else if (kind == "Ieeeg3")
        {
          typename SystemModelData<RealT, IdxT>::Ieeeg3DataT ieeeg3;
          raw_component.get_to(ieeeg3);
          sm.ieeeg3.push_back(ieeeg3);
        }
        else if (kind == "Ieeeg3ge")
        {
          typename SystemModelData<RealT, IdxT>::Ieeeg3geDataT ieeeg3ge;
          raw_component.get_to(ieeeg3ge);
          sm.ieeeg3ge.push_back(ieeeg3ge);
        }
        else if (kind == "Ieesgo")
        {
          typename SystemModelData<RealT, IdxT>::IeesgoDataT ieesgo;
          raw_component.get_to(ieesgo);
          sm.ieesgo.push_back(ieesgo);
        }
        else if (kind == "Ieesgod")
        {
          typename SystemModelData<RealT, IdxT>::IeesgodDataT ieesgod;
          raw_component.get_to(ieesgod);
          sm.ieesgod.push_back(ieesgod);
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
        else if (kind == "Tgov1d")
        {
          typename SystemModelData<RealT, IdxT>::Tgov1dDataT tgov1d;
          raw_component.get_to(tgov1d);
          sm.tgov1d.push_back(tgov1d);
        }
        else if (kind == "Tgov2")
        {
          typename SystemModelData<RealT, IdxT>::Tgov2DataT tgov2;
          raw_component.get_to(tgov2);
          sm.tgov2.push_back(tgov2);
        }
        else if (kind == "Tgov3")
        {
          typename SystemModelData<RealT, IdxT>::Tgov3DataT tgov3;
          raw_component.get_to(tgov3);
          sm.tgov3.push_back(tgov3);
        }
        else if (kind == "Tgov5")
        {
          typename SystemModelData<RealT, IdxT>::Tgov5DataT tgov5;
          raw_component.get_to(tgov5);
          sm.tgov5.push_back(tgov5);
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
        else if (kind == "Uccpss")
        {
          typename SystemModelData<RealT, IdxT>::UccpssDataT uccpss;
          raw_component.get_to(uccpss);
          sm.uccpss.push_back(uccpss);
        }
        else if (kind == "Uhrsg")
        {
          typename SystemModelData<RealT, IdxT>::UhrsgDataT uhrsg;
          raw_component.get_to(uhrsg);
          sm.uhrsg.push_back(uhrsg);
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
        else if (kind == "Wesgov")
        {
          typename SystemModelData<RealT, IdxT>::WesgovDataT wesgov;
          raw_component.get_to(wesgov);
          sm.wesgov.push_back(wesgov);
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
        else if (kind == "Wshygp")
        {
          typename SystemModelData<RealT, IdxT>::WshygpDataT wshygp;
          raw_component.get_to(wshygp);
          sm.wshygp.push_back(wshygp);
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
        else if (kind == "Ac10c")
        {
          typename SystemModelData<RealT, IdxT>::Ac10cDataT ac10c;
          raw_component.get_to(ac10c);
          sm.ac10c.push_back(ac10c);
        }
        else if (kind == "Ac11c")
        {
          typename SystemModelData<RealT, IdxT>::Ac11cDataT ac11c;
          raw_component.get_to(ac11c);
          sm.ac11c.push_back(ac11c);
        }
        else if (kind == "Ac1c")
        {
          typename SystemModelData<RealT, IdxT>::Ac1cDataT ac1c;
          raw_component.get_to(ac1c);
          sm.ac1c.push_back(ac1c);
        }
        else if (kind == "Ac2c")
        {
          typename SystemModelData<RealT, IdxT>::Ac2cDataT ac2c;
          raw_component.get_to(ac2c);
          sm.ac2c.push_back(ac2c);
        }
        else if (kind == "Ac3c")
        {
          typename SystemModelData<RealT, IdxT>::Ac3cDataT ac3c;
          raw_component.get_to(ac3c);
          sm.ac3c.push_back(ac3c);
        }
        else if (kind == "Ac4c")
        {
          typename SystemModelData<RealT, IdxT>::Ac4cDataT ac4c;
          raw_component.get_to(ac4c);
          sm.ac4c.push_back(ac4c);
        }
        else if (kind == "Ac5c")
        {
          typename SystemModelData<RealT, IdxT>::Ac5cDataT ac5c;
          raw_component.get_to(ac5c);
          sm.ac5c.push_back(ac5c);
        }
        else if (kind == "Ac6c")
        {
          typename SystemModelData<RealT, IdxT>::Ac6cDataT ac6c;
          raw_component.get_to(ac6c);
          sm.ac6c.push_back(ac6c);
        }
        else if (kind == "Ac7c")
        {
          typename SystemModelData<RealT, IdxT>::Ac7cDataT ac7c;
          raw_component.get_to(ac7c);
          sm.ac7c.push_back(ac7c);
        }
        else if (kind == "Ac8b")
        {
          typename SystemModelData<RealT, IdxT>::Ac8bDataT ac8b;
          raw_component.get_to(ac8b);
          sm.ac8b.push_back(ac8b);
        }
        else if (kind == "Ac8c")
        {
          typename SystemModelData<RealT, IdxT>::Ac8cDataT ac8c;
          raw_component.get_to(ac8c);
          sm.ac8c.push_back(ac8c);
        }
        else if (kind == "Ac9c")
        {
          typename SystemModelData<RealT, IdxT>::Ac9cDataT ac9c;
          raw_component.get_to(ac9c);
          sm.ac9c.push_back(ac9c);
        }
        else if (kind == "Bbsex1")
        {
          typename SystemModelData<RealT, IdxT>::Bbsex1DataT bbsex1;
          raw_component.get_to(bbsex1);
          sm.bbsex1.push_back(bbsex1);
        }
        else if (kind == "Bpaea")
        {
          typename SystemModelData<RealT, IdxT>::BpaeaDataT bpaea;
          raw_component.get_to(bpaea);
          sm.bpaea.push_back(bpaea);
        }
        else if (kind == "Bpaeb")
        {
          typename SystemModelData<RealT, IdxT>::BpaebDataT bpaeb;
          raw_component.get_to(bpaeb);
          sm.bpaeb.push_back(bpaeb);
        }
        else if (kind == "Bpaec")
        {
          typename SystemModelData<RealT, IdxT>::BpaecDataT bpaec;
          raw_component.get_to(bpaec);
          sm.bpaec.push_back(bpaec);
        }
        else if (kind == "Bpaed")
        {
          typename SystemModelData<RealT, IdxT>::BpaedDataT bpaed;
          raw_component.get_to(bpaed);
          sm.bpaed.push_back(bpaed);
        }
        else if (kind == "Bpaef")
        {
          typename SystemModelData<RealT, IdxT>::BpaefDataT bpaef;
          raw_component.get_to(bpaef);
          sm.bpaef.push_back(bpaef);
        }
        else if (kind == "Bpaeg")
        {
          typename SystemModelData<RealT, IdxT>::BpaegDataT bpaeg;
          raw_component.get_to(bpaeg);
          sm.bpaeg.push_back(bpaeg);
        }
        else if (kind == "Bpaej")
        {
          typename SystemModelData<RealT, IdxT>::BpaejDataT bpaej;
          raw_component.get_to(bpaej);
          sm.bpaej.push_back(bpaej);
        }
        else if (kind == "Bpaek")
        {
          typename SystemModelData<RealT, IdxT>::BpaekDataT bpaek;
          raw_component.get_to(bpaek);
          sm.bpaek.push_back(bpaek);
        }
        else if (kind == "Bpafa")
        {
          typename SystemModelData<RealT, IdxT>::BpafaDataT bpafa;
          raw_component.get_to(bpafa);
          sm.bpafa.push_back(bpafa);
        }
        else if (kind == "Bpafb")
        {
          typename SystemModelData<RealT, IdxT>::BpafbDataT bpafb;
          raw_component.get_to(bpafb);
          sm.bpafb.push_back(bpafb);
        }
        else if (kind == "Bpafc")
        {
          typename SystemModelData<RealT, IdxT>::BpafcDataT bpafc;
          raw_component.get_to(bpafc);
          sm.bpafc.push_back(bpafc);
        }
        else if (kind == "Bpafd")
        {
          typename SystemModelData<RealT, IdxT>::BpafdDataT bpafd;
          raw_component.get_to(bpafd);
          sm.bpafd.push_back(bpafd);
        }
        else if (kind == "Bpafe")
        {
          typename SystemModelData<RealT, IdxT>::BpafeDataT bpafe;
          raw_component.get_to(bpafe);
          sm.bpafe.push_back(bpafe);
        }
        else if (kind == "Bpaff")
        {
          typename SystemModelData<RealT, IdxT>::BpaffDataT bpaff;
          raw_component.get_to(bpaff);
          sm.bpaff.push_back(bpaff);
        }
        else if (kind == "Bpafg")
        {
          typename SystemModelData<RealT, IdxT>::BpafgDataT bpafg;
          raw_component.get_to(bpafg);
          sm.bpafg.push_back(bpafg);
        }
        else if (kind == "Bpafh")
        {
          typename SystemModelData<RealT, IdxT>::BpafhDataT bpafh;
          raw_component.get_to(bpafh);
          sm.bpafh.push_back(bpafh);
        }
        else if (kind == "Bpafj")
        {
          typename SystemModelData<RealT, IdxT>::BpafjDataT bpafj;
          raw_component.get_to(bpafj);
          sm.bpafj.push_back(bpafj);
        }
        else if (kind == "Bpafk")
        {
          typename SystemModelData<RealT, IdxT>::BpafkDataT bpafk;
          raw_component.get_to(bpafk);
          sm.bpafk.push_back(bpafk);
        }
        else if (kind == "Bpafl")
        {
          typename SystemModelData<RealT, IdxT>::BpaflDataT bpafl;
          raw_component.get_to(bpafl);
          sm.bpafl.push_back(bpafl);
        }
        else if (kind == "Celin")
        {
          typename SystemModelData<RealT, IdxT>::CelinDataT celin;
          raw_component.get_to(celin);
          sm.celin.push_back(celin);
        }
        else if (kind == "Dc1c")
        {
          typename SystemModelData<RealT, IdxT>::Dc1cDataT dc1c;
          raw_component.get_to(dc1c);
          sm.dc1c.push_back(dc1c);
        }
        else if (kind == "Dc2c")
        {
          typename SystemModelData<RealT, IdxT>::Dc2cDataT dc2c;
          raw_component.get_to(dc2c);
          sm.dc2c.push_back(dc2c);
        }
        else if (kind == "Dc4c")
        {
          typename SystemModelData<RealT, IdxT>::Dc4cDataT dc4c;
          raw_component.get_to(dc4c);
          sm.dc4c.push_back(dc4c);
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
        else if (kind == "Esac6a")
        {
          typename SystemModelData<RealT, IdxT>::Esac6aDataT esac6a;
          raw_component.get_to(esac6a);
          sm.esac6a.push_back(esac6a);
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
        else if (kind == "Esac8bge")
        {
          typename SystemModelData<RealT, IdxT>::Esac8bgeDataT esac8bge;
          raw_component.get_to(esac8bge);
          sm.esac8bge.push_back(esac8bge);
        }
        else if (kind == "Esdc2a")
        {
          typename SystemModelData<RealT, IdxT>::Esdc2aDataT esdc2a;
          raw_component.get_to(esdc2a);
          sm.esdc2a.push_back(esdc2a);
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
        else if (kind == "Esst4b")
        {
          typename SystemModelData<RealT, IdxT>::Esst4bDataT esst4b;
          raw_component.get_to(esst4b);
          sm.esst4b.push_back(esst4b);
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
        else if (kind == "Esurry")
        {
          typename SystemModelData<RealT, IdxT>::EsurryDataT esurry;
          raw_component.get_to(esurry);
          sm.esurry.push_back(esurry);
        }
        else if (kind == "Ex2000")
        {
          typename SystemModelData<RealT, IdxT>::Ex2000DataT ex2000;
          raw_component.get_to(ex2000);
          sm.ex2000.push_back(ex2000);
        }
        else if (kind == "Exac1")
        {
          typename SystemModelData<RealT, IdxT>::Exac1DataT exac1;
          raw_component.get_to(exac1);
          sm.exac1.push_back(exac1);
        }
        else if (kind == "Exac1a")
        {
          typename SystemModelData<RealT, IdxT>::Exac1aDataT exac1a;
          raw_component.get_to(exac1a);
          sm.exac1a.push_back(exac1a);
        }
        else if (kind == "Exac1m")
        {
          typename SystemModelData<RealT, IdxT>::Exac1mDataT exac1m;
          raw_component.get_to(exac1m);
          sm.exac1m.push_back(exac1m);
        }
        else if (kind == "Exac2")
        {
          typename SystemModelData<RealT, IdxT>::Exac2DataT exac2;
          raw_component.get_to(exac2);
          sm.exac2.push_back(exac2);
        }
        else if (kind == "Exac3")
        {
          typename SystemModelData<RealT, IdxT>::Exac3DataT exac3;
          raw_component.get_to(exac3);
          sm.exac3.push_back(exac3);
        }
        else if (kind == "Exac3a")
        {
          typename SystemModelData<RealT, IdxT>::Exac3aDataT exac3a;
          raw_component.get_to(exac3a);
          sm.exac3a.push_back(exac3a);
        }
        else if (kind == "Exac4")
        {
          typename SystemModelData<RealT, IdxT>::Exac4DataT exac4;
          raw_component.get_to(exac4);
          sm.exac4.push_back(exac4);
        }
        else if (kind == "Exac6a")
        {
          typename SystemModelData<RealT, IdxT>::Exac6aDataT exac6a;
          raw_component.get_to(exac6a);
          sm.exac6a.push_back(exac6a);
        }
        else if (kind == "Exac8b")
        {
          typename SystemModelData<RealT, IdxT>::Exac8bDataT exac8b;
          raw_component.get_to(exac8b);
          sm.exac8b.push_back(exac8b);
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
        else if (kind == "Exdc1")
        {
          typename SystemModelData<RealT, IdxT>::Exdc1DataT exdc1;
          raw_component.get_to(exdc1);
          sm.exdc1.push_back(exdc1);
        }
        else if (kind == "Exdc2a")
        {
          typename SystemModelData<RealT, IdxT>::Exdc2aDataT exdc2a;
          raw_component.get_to(exdc2a);
          sm.exdc2a.push_back(exdc2a);
        }
        else if (kind == "Exdc2ge")
        {
          typename SystemModelData<RealT, IdxT>::Exdc2geDataT exdc2ge;
          raw_component.get_to(exdc2ge);
          sm.exdc2ge.push_back(exdc2ge);
        }
        else if (kind == "Exdc2pti")
        {
          typename SystemModelData<RealT, IdxT>::Exdc2ptiDataT exdc2pti;
          raw_component.get_to(exdc2pti);
          sm.exdc2pti.push_back(exdc2pti);
        }
        else if (kind == "Exdc4")
        {
          typename SystemModelData<RealT, IdxT>::Exdc4DataT exdc4;
          raw_component.get_to(exdc4);
          sm.exdc4.push_back(exdc4);
        }
        else if (kind == "Exeli")
        {
          typename SystemModelData<RealT, IdxT>::ExeliDataT exeli;
          raw_component.get_to(exeli);
          sm.exeli.push_back(exeli);
        }
        else if (kind == "Exivo")
        {
          typename SystemModelData<RealT, IdxT>::ExivoDataT exivo;
          raw_component.get_to(exivo);
          sm.exivo.push_back(exivo);
        }
        else if (kind == "Expic1")
        {
          typename SystemModelData<RealT, IdxT>::Expic1DataT expic1;
          raw_component.get_to(expic1);
          sm.expic1.push_back(expic1);
        }
        else if (kind == "Exst1ge")
        {
          typename SystemModelData<RealT, IdxT>::Exst1geDataT exst1ge;
          raw_component.get_to(exst1ge);
          sm.exst1ge.push_back(exst1ge);
        }
        else if (kind == "Exst1pti")
        {
          typename SystemModelData<RealT, IdxT>::Exst1ptiDataT exst1pti;
          raw_component.get_to(exst1pti);
          sm.exst1pti.push_back(exst1pti);
        }
        else if (kind == "Exst2")
        {
          typename SystemModelData<RealT, IdxT>::Exst2DataT exst2;
          raw_component.get_to(exst2);
          sm.exst2.push_back(exst2);
        }
        else if (kind == "Exst2a")
        {
          typename SystemModelData<RealT, IdxT>::Exst2aDataT exst2a;
          raw_component.get_to(exst2a);
          sm.exst2a.push_back(exst2a);
        }
        else if (kind == "Exst3")
        {
          typename SystemModelData<RealT, IdxT>::Exst3DataT exst3;
          raw_component.get_to(exst3);
          sm.exst3.push_back(exst3);
        }
        else if (kind == "Exst3a")
        {
          typename SystemModelData<RealT, IdxT>::Exst3aDataT exst3a;
          raw_component.get_to(exst3a);
          sm.exst3a.push_back(exst3a);
        }
        else if (kind == "Exst4b")
        {
          typename SystemModelData<RealT, IdxT>::Exst4bDataT exst4b;
          raw_component.get_to(exst4b);
          sm.exst4b.push_back(exst4b);
        }
        else if (kind == "Ieeet2")
        {
          typename SystemModelData<RealT, IdxT>::Ieeet2DataT ieeet2;
          raw_component.get_to(ieeet2);
          sm.ieeet2.push_back(ieeet2);
        }
        else if (kind == "Ieeet3")
        {
          typename SystemModelData<RealT, IdxT>::Ieeet3DataT ieeet3;
          raw_component.get_to(ieeet3);
          sm.ieeet3.push_back(ieeet3);
        }
        else if (kind == "Ieeet4")
        {
          typename SystemModelData<RealT, IdxT>::Ieeet4DataT ieeet4;
          raw_component.get_to(ieeet4);
          sm.ieeet4.push_back(ieeet4);
        }
        else if (kind == "Ieeet5")
        {
          typename SystemModelData<RealT, IdxT>::Ieeet5DataT ieeet5;
          raw_component.get_to(ieeet5);
          sm.ieeet5.push_back(ieeet5);
        }
        else if (kind == "Ieeex1")
        {
          typename SystemModelData<RealT, IdxT>::Ieeex1DataT ieeex1;
          raw_component.get_to(ieeex1);
          sm.ieeex1.push_back(ieeex1);
        }
        else if (kind == "Ieeex2")
        {
          typename SystemModelData<RealT, IdxT>::Ieeex2DataT ieeex2;
          raw_component.get_to(ieeex2);
          sm.ieeex2.push_back(ieeex2);
        }
        else if (kind == "Ieeex3")
        {
          typename SystemModelData<RealT, IdxT>::Ieeex3DataT ieeex3;
          raw_component.get_to(ieeex3);
          sm.ieeex3.push_back(ieeex3);
        }
        else if (kind == "Ieeex4")
        {
          typename SystemModelData<RealT, IdxT>::Ieeex4DataT ieeex4;
          raw_component.get_to(ieeex4);
          sm.ieeex4.push_back(ieeex4);
        }
        else if (kind == "Ieet1a")
        {
          typename SystemModelData<RealT, IdxT>::Ieet1aDataT ieet1a;
          raw_component.get_to(ieet1a);
          sm.ieet1a.push_back(ieet1a);
        }
        else if (kind == "Ieet1b")
        {
          typename SystemModelData<RealT, IdxT>::Ieet1bDataT ieet1b;
          raw_component.get_to(ieet1b);
          sm.ieet1b.push_back(ieet1b);
        }
        else if (kind == "Ieet5a")
        {
          typename SystemModelData<RealT, IdxT>::Ieet5aDataT ieet5a;
          raw_component.get_to(ieet5a);
          sm.ieet5a.push_back(ieet5a);
        }
        else if (kind == "Ieex2a")
        {
          typename SystemModelData<RealT, IdxT>::Ieex2aDataT ieex2a;
          raw_component.get_to(ieex2a);
          sm.ieex2a.push_back(ieex2a);
        }
        else if (kind == "Ivoex")
        {
          typename SystemModelData<RealT, IdxT>::IvoexDataT ivoex;
          raw_component.get_to(ivoex);
          sm.ivoex.push_back(ivoex);
        }
        else if (kind == "Mexs")
        {
          typename SystemModelData<RealT, IdxT>::MexsDataT mexs;
          raw_component.get_to(mexs);
          sm.mexs.push_back(mexs);
        }
        else if (kind == "Rexs")
        {
          typename SystemModelData<RealT, IdxT>::RexsDataT rexs;
          raw_component.get_to(rexs);
          sm.rexs.push_back(rexs);
        }
        else if (kind == "Rexsy1")
        {
          typename SystemModelData<RealT, IdxT>::Rexsy1DataT rexsy1;
          raw_component.get_to(rexsy1);
          sm.rexsy1.push_back(rexsy1);
        }
        else if (kind == "Rexsys")
        {
          typename SystemModelData<RealT, IdxT>::RexsysDataT rexsys;
          raw_component.get_to(rexsys);
          sm.rexsys.push_back(rexsys);
        }
        else if (kind == "Scrx")
        {
          typename SystemModelData<RealT, IdxT>::ScrxDataT scrx;
          raw_component.get_to(scrx);
          sm.scrx.push_back(scrx);
        }
        else if (kind == "Sexsge")
        {
          typename SystemModelData<RealT, IdxT>::SexsgeDataT sexsge;
          raw_component.get_to(sexsge);
          sm.sexsge.push_back(sexsge);
        }
        else if (kind == "St10c")
        {
          typename SystemModelData<RealT, IdxT>::St10cDataT st10c;
          raw_component.get_to(st10c);
          sm.st10c.push_back(st10c);
        }
        else if (kind == "St1c")
        {
          typename SystemModelData<RealT, IdxT>::St1cDataT st1c;
          raw_component.get_to(st1c);
          sm.st1c.push_back(st1c);
        }
        else if (kind == "St2c")
        {
          typename SystemModelData<RealT, IdxT>::St2cDataT st2c;
          raw_component.get_to(st2c);
          sm.st2c.push_back(st2c);
        }
        else if (kind == "St3c")
        {
          typename SystemModelData<RealT, IdxT>::St3cDataT st3c;
          raw_component.get_to(st3c);
          sm.st3c.push_back(st3c);
        }
        else if (kind == "St4c")
        {
          typename SystemModelData<RealT, IdxT>::St4cDataT st4c;
          raw_component.get_to(st4c);
          sm.st4c.push_back(st4c);
        }
        else if (kind == "St5c")
        {
          typename SystemModelData<RealT, IdxT>::St5cDataT st5c;
          raw_component.get_to(st5c);
          sm.st5c.push_back(st5c);
        }
        else if (kind == "St6c")
        {
          typename SystemModelData<RealT, IdxT>::St6cDataT st6c;
          raw_component.get_to(st6c);
          sm.st6c.push_back(st6c);
        }
        else if (kind == "St6cpti")
        {
          typename SystemModelData<RealT, IdxT>::St6cptiDataT st6cpti;
          raw_component.get_to(st6cpti);
          sm.st6cpti.push_back(st6cpti);
        }
        else if (kind == "St7c")
        {
          typename SystemModelData<RealT, IdxT>::St7cDataT st7c;
          raw_component.get_to(st7c);
          sm.st7c.push_back(st7c);
        }
        else if (kind == "St8c")
        {
          typename SystemModelData<RealT, IdxT>::St8cDataT st8c;
          raw_component.get_to(st8c);
          sm.st8c.push_back(st8c);
        }
        else if (kind == "St9c")
        {
          typename SystemModelData<RealT, IdxT>::St9cDataT st9c;
          raw_component.get_to(st9c);
          sm.st9c.push_back(st9c);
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
        else if (kind == "Basoel2")
        {
          typename SystemModelData<RealT, IdxT>::Basoel2DataT basoel2;
          raw_component.get_to(basoel2);
          sm.basoel2.push_back(basoel2);
        }
        else if (kind == "Bpasf")
        {
          typename SystemModelData<RealT, IdxT>::BpasfDataT bpasf;
          raw_component.get_to(bpasf);
          sm.bpasf.push_back(bpasf);
        }
        else if (kind == "Iee2st")
        {
          typename SystemModelData<RealT, IdxT>::Iee2stDataT iee2st;
          raw_component.get_to(iee2st);
          sm.iee2st.push_back(iee2st);
        }
        else if (kind == "Ivost")
        {
          typename SystemModelData<RealT, IdxT>::IvostDataT ivost;
          raw_component.get_to(ivost);
          sm.ivost.push_back(ivost);
        }
        else if (kind == "Maxex1")
        {
          typename SystemModelData<RealT, IdxT>::Maxex1DataT maxex1;
          raw_component.get_to(maxex1);
          sm.maxex1.push_back(maxex1);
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
        else if (kind == "Mnlex2")
        {
          typename SystemModelData<RealT, IdxT>::Mnlex2DataT mnlex2;
          raw_component.get_to(mnlex2);
          sm.mnlex2.push_back(mnlex2);
        }
        else if (kind == "Mnlex3")
        {
          typename SystemModelData<RealT, IdxT>::Mnlex3DataT mnlex3;
          raw_component.get_to(mnlex3);
          sm.mnlex3.push_back(mnlex3);
        }
        else if (kind == "Oel1")
        {
          typename SystemModelData<RealT, IdxT>::Oel1DataT oel1;
          raw_component.get_to(oel1);
          sm.oel1.push_back(oel1);
        }
        else if (kind == "Oel1b")
        {
          typename SystemModelData<RealT, IdxT>::Oel1bDataT oel1b;
          raw_component.get_to(oel1b);
          sm.oel1b.push_back(oel1b);
        }
        else if (kind == "Oel2c")
        {
          typename SystemModelData<RealT, IdxT>::Oel2cDataT oel2c;
          raw_component.get_to(oel2c);
          sm.oel2c.push_back(oel2c);
        }
        else if (kind == "Oel3c")
        {
          typename SystemModelData<RealT, IdxT>::Oel3cDataT oel3c;
          raw_component.get_to(oel3c);
          sm.oel3c.push_back(oel3c);
        }
        else if (kind == "Oel4c")
        {
          typename SystemModelData<RealT, IdxT>::Oel4cDataT oel4c;
          raw_component.get_to(oel4c);
          sm.oel4c.push_back(oel4c);
        }
        else if (kind == "Oel5c")
        {
          typename SystemModelData<RealT, IdxT>::Oel5cDataT oel5c;
          raw_component.get_to(oel5c);
          sm.oel5c.push_back(oel5c);
        }
        else if (kind == "Pfqrg")
        {
          typename SystemModelData<RealT, IdxT>::PfqrgDataT pfqrg;
          raw_component.get_to(pfqrg);
          sm.pfqrg.push_back(pfqrg);
        }
        else if (kind == "Pss1a")
        {
          typename SystemModelData<RealT, IdxT>::Pss1aDataT pss1a;
          raw_component.get_to(pss1a);
          sm.pss1a.push_back(pss1a);
        }
        else if (kind == "Pss2a")
        {
          typename SystemModelData<RealT, IdxT>::Pss2aDataT pss2a;
          raw_component.get_to(pss2a);
          sm.pss2a.push_back(pss2a);
        }
        else if (kind == "Pss2b")
        {
          typename SystemModelData<RealT, IdxT>::Pss2bDataT pss2b;
          raw_component.get_to(pss2b);
          sm.pss2b.push_back(pss2b);
        }
        else if (kind == "Pss2c")
        {
          typename SystemModelData<RealT, IdxT>::Pss2cDataT pss2c;
          raw_component.get_to(pss2c);
          sm.pss2c.push_back(pss2c);
        }
        else if (kind == "Pss3b")
        {
          typename SystemModelData<RealT, IdxT>::Pss3bDataT pss3b;
          raw_component.get_to(pss3b);
          sm.pss3b.push_back(pss3b);
        }
        else if (kind == "Pss3c")
        {
          typename SystemModelData<RealT, IdxT>::Pss3cDataT pss3c;
          raw_component.get_to(pss3c);
          sm.pss3c.push_back(pss3c);
        }
        else if (kind == "Pss4b")
        {
          typename SystemModelData<RealT, IdxT>::Pss4bDataT pss4b;
          raw_component.get_to(pss4b);
          sm.pss4b.push_back(pss4b);
        }
        else if (kind == "Pss4c")
        {
          typename SystemModelData<RealT, IdxT>::Pss4cDataT pss4c;
          raw_component.get_to(pss4c);
          sm.pss4c.push_back(pss4c);
        }
        else if (kind == "Pss5c")
        {
          typename SystemModelData<RealT, IdxT>::Pss5cDataT pss5c;
          raw_component.get_to(pss5c);
          sm.pss5c.push_back(pss5c);
        }
        else if (kind == "Pss6c")
        {
          typename SystemModelData<RealT, IdxT>::Pss6cDataT pss6c;
          raw_component.get_to(pss6c);
          sm.pss6c.push_back(pss6c);
        }
        else if (kind == "Pss7c")
        {
          typename SystemModelData<RealT, IdxT>::Pss7cDataT pss7c;
          raw_component.get_to(pss7c);
          sm.pss7c.push_back(pss7c);
        }
        else if (kind == "Psssb")
        {
          typename SystemModelData<RealT, IdxT>::PsssbDataT psssb;
          raw_component.get_to(psssb);
          sm.psssb.push_back(psssb);
        }
        else if (kind == "Psssh")
        {
          typename SystemModelData<RealT, IdxT>::PssshDataT psssh;
          raw_component.get_to(psssh);
          sm.psssh.push_back(psssh);
        }
        else if (kind == "Ptist1")
        {
          typename SystemModelData<RealT, IdxT>::Ptist1DataT ptist1;
          raw_component.get_to(ptist1);
          sm.ptist1.push_back(ptist1);
        }
        else if (kind == "Ptist3")
        {
          typename SystemModelData<RealT, IdxT>::Ptist3DataT ptist3;
          raw_component.get_to(ptist3);
          sm.ptist3.push_back(ptist3);
        }
        else if (kind == "Scl1c")
        {
          typename SystemModelData<RealT, IdxT>::Scl1cDataT scl1c;
          raw_component.get_to(scl1c);
          sm.scl1c.push_back(scl1c);
        }
        else if (kind == "Scl2c")
        {
          typename SystemModelData<RealT, IdxT>::Scl2cDataT scl2c;
          raw_component.get_to(scl2c);
          sm.scl2c.push_back(scl2c);
        }
        else if (kind == "St2cut")
        {
          typename SystemModelData<RealT, IdxT>::St2cutDataT st2cut;
          raw_component.get_to(st2cut);
          sm.st2cut.push_back(st2cut);
        }
        else if (kind == "Stab1")
        {
          typename SystemModelData<RealT, IdxT>::Stab1DataT stab1;
          raw_component.get_to(stab1);
          sm.stab1.push_back(stab1);
        }
        else if (kind == "Stab2a")
        {
          typename SystemModelData<RealT, IdxT>::Stab2aDataT stab2a;
          raw_component.get_to(stab2a);
          sm.stab2a.push_back(stab2a);
        }
        else if (kind == "Stab3")
        {
          typename SystemModelData<RealT, IdxT>::Stab3DataT stab3;
          raw_component.get_to(stab3);
          sm.stab3.push_back(stab3);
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
        else if (kind == "Uel2c")
        {
          typename SystemModelData<RealT, IdxT>::Uel2cDataT uel2c;
          raw_component.get_to(uel2c);
          sm.uel2c.push_back(uel2c);
        }
        else if (kind == "Wsccst")
        {
          typename SystemModelData<RealT, IdxT>::WsccstDataT wsccst;
          raw_component.get_to(wsccst);
          sm.wsccst.push_back(wsccst);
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
      applyDeviceState(devices, sm.chsvct);
      applyDeviceState(devices, sm.cimtr1);
      applyDeviceState(devices, sm.cimtr3);
      applyDeviceState(devices, sm.cstatt);
      applyDeviceState(devices, sm.csvgn1);
      applyDeviceState(devices, sm.csvgn3);
      applyDeviceState(devices, sm.csvgn5);
      applyDeviceState(devices, sm.csvgn6);
      applyDeviceState(devices, sm.dera);
      applyDeviceState(devices, sm.dgpv);
      applyDeviceState(devices, sm.genind);
      applyDeviceState(devices, sm.genwri);
      applyDeviceState(devices, sm.gewtg);
      applyDeviceState(devices, sm.pv1g);
      applyDeviceState(devices, sm.pvd1);
      applyDeviceState(devices, sm.regcb);
      applyDeviceState(devices, sm.regcc);
      applyDeviceState(devices, sm.regfma1);
      applyDeviceState(devices, sm.regfmb1);
      applyDeviceState(devices, sm.regfmc1);
      applyDeviceState(devices, sm.stcon);
      applyDeviceState(devices, sm.svcwsc);
      applyDeviceState(devices, sm.svsmo1);
      applyDeviceState(devices, sm.svsmo3);
      applyDeviceState(devices, sm.vhvdc1);
      applyDeviceState(devices, sm.vhvdc2);
      applyDeviceState(devices, sm.vscdct);
      applyDeviceState(devices, sm.vwscc);
      applyDeviceState(devices, sm.wt1g);
      applyDeviceState(devices, sm.wt1g1);
      applyDeviceState(devices, sm.wt2g);
      applyDeviceState(devices, sm.wt2g1);
      applyDeviceState(devices, sm.wt3g);
      applyDeviceState(devices, sm.wt3g1);
      applyDeviceState(devices, sm.wt3g2);
      applyDeviceState(devices, sm.wt4g);
      applyDeviceState(devices, sm.wt4g1);
      applyDeviceState(devices, sm.reecb);
      applyDeviceState(devices, sm.wtdta1);
      applyDeviceState(devices, sm.wtgta);
      applyDeviceState(devices, sm.wtgtb);
      applyDeviceState(devices, sm.wtgara);
      applyDeviceState(devices, sm.wtgtrqa);
      applyDeviceState(devices, sm.wtgpta);
      applyDeviceState(devices, sm.wtgptb);
      applyDeviceState(devices, sm.wt2e);
      applyDeviceState(devices, sm.wt2e1);
      applyDeviceState(devices, sm.wt1t);
      applyDeviceState(devices, sm.wt12t1);
      applyDeviceState(devices, sm.wt2p);
      applyDeviceState(devices, sm.wt12a1);
      applyDeviceState(devices, sm.wt3e1);
      applyDeviceState(devices, sm.wt4e);
      applyDeviceState(devices, sm.wt4e1);
      applyDeviceState(devices, sm.exwtg1);
      applyDeviceState(devices, sm.exwtge);
      applyDeviceState(devices, sm.ewtgfc);
      applyDeviceState(devices, sm.wndtge);
      applyDeviceState(devices, sm.wndtrb);
      applyDeviceState(devices, sm.wt3t);
      applyDeviceState(devices, sm.wt3t1);
      applyDeviceState(devices, sm.wt3p1);
      applyDeviceState(devices, sm.wt4t);
      applyDeviceState(devices, sm.pv1e);
      applyDeviceState(devices, sm.reeca);
      applyDeviceState(devices, sm.reecc);
      applyDeviceState(devices, sm.reecd);
      applyDeviceState(devices, sm.reece);
      applyDeviceState(devices, sm.repca);
      applyDeviceState(devices, sm.wtgwgoa);
      applyDeviceState(devices, sm.lcfb1);
      applyDeviceState(devices, sm.lcfb1pti);
      applyDeviceState(devices, sm.pauxss1a);
      applyDeviceState(devices, sm.pf1);
      applyDeviceState(devices, sm.pf2);
      applyDeviceState(devices, sm.repcb);
      applyDeviceState(devices, sm.repcc);
      applyDeviceState(devices, sm.repcd);
      applyDeviceState(devices, sm.repcgfmc1);
      applyDeviceState(devices, sm.var1);
      applyDeviceState(devices, sm.var2);
      applyDeviceState(devices, sm.genrou);
      applyDeviceState(devices, sm.gensal);
      applyDeviceState(devices, sm.genclassical);
      applyDeviceState(devices, sm.genpwfluxdecay);
      applyDeviceState(devices, sm.genpwtwoaxis);
      applyDeviceState(devices, sm.genqec);
      applyDeviceState(devices, sm.genqej);
      applyDeviceState(devices, sm.genroe);
      applyDeviceState(devices, sm.gensae);
      applyDeviceState(devices, sm.gentpf);
      applyDeviceState(devices, sm.gentpj);
      applyDeviceState(devices, sm.gentra);
      applyDeviceState(devices, sm.loadz);
      applyDeviceState(devices, sm.loadzip);
      applyDeviceState(devices, sm.bpainductionmotori);
      applyDeviceState(devices, sm.bpatypela);
      applyDeviceState(devices, sm.bpatypelb);
      applyDeviceState(devices, sm.cim5);
      applyDeviceState(devices, sm.cim5ptr);
      applyDeviceState(devices, sm.cim6);
      applyDeviceState(devices, sm.cimtr2);
      applyDeviceState(devices, sm.cimw);
      applyDeviceState(devices, sm.cmld);
      applyDeviceState(devices, sm.cmpldw);
      applyDeviceState(devices, sm.cmpldwnf);
      applyDeviceState(devices, sm.dlight);
      applyDeviceState(devices, sm.extl);
      applyDeviceState(devices, sm.ieel);
      applyDeviceState(devices, sm.indmot1p);
      applyDeviceState(devices, sm.indmot1pptr);
      applyDeviceState(devices, sm.indmot3pa);
      applyDeviceState(devices, sm.ld1pac);
      applyDeviceState(devices, sm.ldelec);
      applyDeviceState(devices, sm.ldev1);
      applyDeviceState(devices, sm.ldfr);
      applyDeviceState(devices, sm.ldvfda);
      applyDeviceState(devices, sm.motor1);
      applyDeviceState(devices, sm.motorc);
      applyDeviceState(devices, sm.motorcmp);
      applyDeviceState(devices, sm.motorw);
      applyDeviceState(devices, sm.motorx);
      applyDeviceState(devices, sm.perc1);
      applyDeviceState(devices, sm.perc2);
      applyDeviceState(devices, sm.wscc);
      applyDeviceState(devices, sm.gov);
      applyDeviceState(devices, sm.esdc1a);
      applyDeviceState(devices, sm.gastpti);
      applyDeviceState(devices, sm.hygov);
      applyDeviceState(devices, sm.bbgov1);
      applyDeviceState(devices, sm.bpagg);
      applyDeviceState(devices, sm.bpagh);
      applyDeviceState(devices, sm.bpagsta);
      applyDeviceState(devices, sm.bpagstb);
      applyDeviceState(devices, sm.bpagstc);
      applyDeviceState(devices, sm.bpagwtw);
      applyDeviceState(devices, sm.ccbt1);
      applyDeviceState(devices, sm.crcmgv);
      applyDeviceState(devices, sm.degov);
      applyDeviceState(devices, sm.degov1);
      applyDeviceState(devices, sm.g2wscc);
      applyDeviceState(devices, sm.gast2a);
      applyDeviceState(devices, sm.gast2aair);
      applyDeviceState(devices, sm.gastd);
      applyDeviceState(devices, sm.gastge);
      applyDeviceState(devices, sm.gastwd);
      applyDeviceState(devices, sm.gastwdair);
      applyDeviceState(devices, sm.ggov1);
      applyDeviceState(devices, sm.ggov2);
      applyDeviceState(devices, sm.ggov3);
      applyDeviceState(devices, sm.gpwscc);
      applyDeviceState(devices, sm.h6b);
      applyDeviceState(devices, sm.h6e);
      applyDeviceState(devices, sm.hrsgsimple);
      applyDeviceState(devices, sm.hyg3);
      applyDeviceState(devices, sm.hygov2);
      applyDeviceState(devices, sm.hygov4);
      applyDeviceState(devices, sm.hygovd);
      applyDeviceState(devices, sm.hygovr);
      applyDeviceState(devices, sm.ieeeg1);
      applyDeviceState(devices, sm.ieeeg1pid);
      applyDeviceState(devices, sm.ieeeg2);
      applyDeviceState(devices, sm.ieeeg3);
      applyDeviceState(devices, sm.ieeeg3ge);
      applyDeviceState(devices, sm.ieesgo);
      applyDeviceState(devices, sm.ieesgod);
      applyDeviceState(devices, sm.isogov1);
      applyDeviceState(devices, sm.pidgov);
      applyDeviceState(devices, sm.tgov1d);
      applyDeviceState(devices, sm.tgov2);
      applyDeviceState(devices, sm.tgov3);
      applyDeviceState(devices, sm.tgov5);
      applyDeviceState(devices, sm.turczt);
      applyDeviceState(devices, sm.ucbgt);
      applyDeviceState(devices, sm.uccpss);
      applyDeviceState(devices, sm.uhrsg);
      applyDeviceState(devices, sm.urgs3t);
      applyDeviceState(devices, sm.w2301);
      applyDeviceState(devices, sm.wehgov);
      applyDeviceState(devices, sm.wesgov);
      applyDeviceState(devices, sm.wpidhy);
      applyDeviceState(devices, sm.wshydd);
      applyDeviceState(devices, sm.wshygp);
      applyDeviceState(devices, sm.wsieg1);
      applyDeviceState(devices, sm.exciter);
      applyDeviceState(devices, sm.sexspti);
      applyDeviceState(devices, sm.ac10c);
      applyDeviceState(devices, sm.ac11c);
      applyDeviceState(devices, sm.ac1c);
      applyDeviceState(devices, sm.ac2c);
      applyDeviceState(devices, sm.ac3c);
      applyDeviceState(devices, sm.ac4c);
      applyDeviceState(devices, sm.ac5c);
      applyDeviceState(devices, sm.ac6c);
      applyDeviceState(devices, sm.ac7c);
      applyDeviceState(devices, sm.ac8b);
      applyDeviceState(devices, sm.ac8c);
      applyDeviceState(devices, sm.ac9c);
      applyDeviceState(devices, sm.bbsex1);
      applyDeviceState(devices, sm.bpaea);
      applyDeviceState(devices, sm.bpaeb);
      applyDeviceState(devices, sm.bpaec);
      applyDeviceState(devices, sm.bpaed);
      applyDeviceState(devices, sm.bpaef);
      applyDeviceState(devices, sm.bpaeg);
      applyDeviceState(devices, sm.bpaej);
      applyDeviceState(devices, sm.bpaek);
      applyDeviceState(devices, sm.bpafa);
      applyDeviceState(devices, sm.bpafb);
      applyDeviceState(devices, sm.bpafc);
      applyDeviceState(devices, sm.bpafd);
      applyDeviceState(devices, sm.bpafe);
      applyDeviceState(devices, sm.bpaff);
      applyDeviceState(devices, sm.bpafg);
      applyDeviceState(devices, sm.bpafh);
      applyDeviceState(devices, sm.bpafj);
      applyDeviceState(devices, sm.bpafk);
      applyDeviceState(devices, sm.bpafl);
      applyDeviceState(devices, sm.celin);
      applyDeviceState(devices, sm.dc1c);
      applyDeviceState(devices, sm.dc2c);
      applyDeviceState(devices, sm.dc4c);
      applyDeviceState(devices, sm.emac1t);
      applyDeviceState(devices, sm.esac1a);
      applyDeviceState(devices, sm.esac2a);
      applyDeviceState(devices, sm.esac3a);
      applyDeviceState(devices, sm.esac4a);
      applyDeviceState(devices, sm.esac5a);
      applyDeviceState(devices, sm.esac6a);
      applyDeviceState(devices, sm.esac7b);
      applyDeviceState(devices, sm.esac8b);
      applyDeviceState(devices, sm.esac8bge);
      applyDeviceState(devices, sm.esdc2a);
      applyDeviceState(devices, sm.esdc3a);
      applyDeviceState(devices, sm.esdc4b);
      applyDeviceState(devices, sm.esst1a);
      applyDeviceState(devices, sm.esst2a);
      applyDeviceState(devices, sm.esst3a);
      applyDeviceState(devices, sm.esst4b);
      applyDeviceState(devices, sm.esst5b);
      applyDeviceState(devices, sm.esst6b);
      applyDeviceState(devices, sm.esst7b);
      applyDeviceState(devices, sm.esurry);
      applyDeviceState(devices, sm.ex2000);
      applyDeviceState(devices, sm.exac1);
      applyDeviceState(devices, sm.exac1a);
      applyDeviceState(devices, sm.exac1m);
      applyDeviceState(devices, sm.exac2);
      applyDeviceState(devices, sm.exac3);
      applyDeviceState(devices, sm.exac3a);
      applyDeviceState(devices, sm.exac4);
      applyDeviceState(devices, sm.exac6a);
      applyDeviceState(devices, sm.exac8b);
      applyDeviceState(devices, sm.exbas);
      applyDeviceState(devices, sm.exbbc);
      applyDeviceState(devices, sm.exdc1);
      applyDeviceState(devices, sm.exdc2a);
      applyDeviceState(devices, sm.exdc2ge);
      applyDeviceState(devices, sm.exdc2pti);
      applyDeviceState(devices, sm.exdc4);
      applyDeviceState(devices, sm.exeli);
      applyDeviceState(devices, sm.exivo);
      applyDeviceState(devices, sm.expic1);
      applyDeviceState(devices, sm.exst1ge);
      applyDeviceState(devices, sm.exst1pti);
      applyDeviceState(devices, sm.exst2);
      applyDeviceState(devices, sm.exst2a);
      applyDeviceState(devices, sm.exst3);
      applyDeviceState(devices, sm.exst3a);
      applyDeviceState(devices, sm.exst4b);
      applyDeviceState(devices, sm.ieeet2);
      applyDeviceState(devices, sm.ieeet3);
      applyDeviceState(devices, sm.ieeet4);
      applyDeviceState(devices, sm.ieeet5);
      applyDeviceState(devices, sm.ieeex1);
      applyDeviceState(devices, sm.ieeex2);
      applyDeviceState(devices, sm.ieeex3);
      applyDeviceState(devices, sm.ieeex4);
      applyDeviceState(devices, sm.ieet1a);
      applyDeviceState(devices, sm.ieet1b);
      applyDeviceState(devices, sm.ieet5a);
      applyDeviceState(devices, sm.ieex2a);
      applyDeviceState(devices, sm.ivoex);
      applyDeviceState(devices, sm.mexs);
      applyDeviceState(devices, sm.rexs);
      applyDeviceState(devices, sm.rexsy1);
      applyDeviceState(devices, sm.rexsys);
      applyDeviceState(devices, sm.scrx);
      applyDeviceState(devices, sm.sexsge);
      applyDeviceState(devices, sm.st10c);
      applyDeviceState(devices, sm.st1c);
      applyDeviceState(devices, sm.st2c);
      applyDeviceState(devices, sm.st3c);
      applyDeviceState(devices, sm.st4c);
      applyDeviceState(devices, sm.st5c);
      applyDeviceState(devices, sm.st6c);
      applyDeviceState(devices, sm.st6cpti);
      applyDeviceState(devices, sm.st7c);
      applyDeviceState(devices, sm.st8c);
      applyDeviceState(devices, sm.st9c);
      applyDeviceState(devices, sm.texs);
      applyDeviceState(devices, sm.urst5t);
      applyDeviceState(devices, sm.stabilizer);
      applyDeviceState(devices, sm.basoel2);
      applyDeviceState(devices, sm.bpasf);
      applyDeviceState(devices, sm.iee2st);
      applyDeviceState(devices, sm.ivost);
      applyDeviceState(devices, sm.maxex1);
      applyDeviceState(devices, sm.maxex2);
      applyDeviceState(devices, sm.mnlex1);
      applyDeviceState(devices, sm.mnlex2);
      applyDeviceState(devices, sm.mnlex3);
      applyDeviceState(devices, sm.oel1);
      applyDeviceState(devices, sm.oel1b);
      applyDeviceState(devices, sm.oel2c);
      applyDeviceState(devices, sm.oel3c);
      applyDeviceState(devices, sm.oel4c);
      applyDeviceState(devices, sm.oel5c);
      applyDeviceState(devices, sm.pfqrg);
      applyDeviceState(devices, sm.pss1a);
      applyDeviceState(devices, sm.pss2a);
      applyDeviceState(devices, sm.pss2b);
      applyDeviceState(devices, sm.pss2c);
      applyDeviceState(devices, sm.pss3b);
      applyDeviceState(devices, sm.pss3c);
      applyDeviceState(devices, sm.pss4b);
      applyDeviceState(devices, sm.pss4c);
      applyDeviceState(devices, sm.pss5c);
      applyDeviceState(devices, sm.pss6c);
      applyDeviceState(devices, sm.pss7c);
      applyDeviceState(devices, sm.psssb);
      applyDeviceState(devices, sm.psssh);
      applyDeviceState(devices, sm.ptist1);
      applyDeviceState(devices, sm.ptist3);
      applyDeviceState(devices, sm.scl1c);
      applyDeviceState(devices, sm.scl2c);
      applyDeviceState(devices, sm.st2cut);
      applyDeviceState(devices, sm.stab1);
      applyDeviceState(devices, sm.stab2a);
      applyDeviceState(devices, sm.stab3);
      applyDeviceState(devices, sm.stab4);
      applyDeviceState(devices, sm.stbsvc);
      applyDeviceState(devices, sm.uel1);
      applyDeviceState(devices, sm.uel2);
      applyDeviceState(devices, sm.uel2c);
      applyDeviceState(devices, sm.wsccst);
      applyDeviceState(devices, sm.constant_source);
      applyDeviceState(devices, sm.function_source);

      for (auto& subsystem : sm.subsystems)
      {
        applyState(state, subsystem);
      }
    }
  } // namespace PhasorDynamics
} // namespace GridKit
