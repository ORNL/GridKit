#include <cassert>
#include <cmath>
#include <format>
#include <iostream>
#include <set>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusFactory.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageOut/BusSignalVoltageOut.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>

// Include all components
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Constructor for the system model
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel()
      : monitor_(std::make_unique<MonitorT>())
    {
    }

    /**
     * @brief Construct a new System Model object
     *
     * @param[in] data - Data structure with complete system data
     *
     * @pre SystemModelData contains consistent connectivity information
     * and physically meaningful model parameters.
     *
     * @post All component models in SystemModelData, including its
     * subsystems, are created, and correctly connected into the system model.
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data)
      : SystemModel(data, {})
    {
    }

    /**
     * @brief Construct a subsystem connected to its parent's buses (external buses)
     *
     * @param[in] data           - Subsystem data with the buses it owns
     * @param[in] external_buses - Parent's buses that subsystem devices may
     * use
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data,
                                                      const std::vector<BusT*>&           external_buses)
      : SystemModel()
    {
      using namespace Governor;
      using namespace Exciter;
      using namespace Stabilizer;
      using namespace Controller;
      using namespace Converter;

      owns_components_ = true;
      id_              = data.id;
      monitor_         = std::make_unique<MonitorT>(time_);

      // Store parsed system bases before constructing data-driven components.
      this->setSystemBase(data.freq_base, data.va_base);

      // Add signal nodes
      for (const auto& signaldata : data.signal)
      {
        signal_nodes_.add(signaldata);
      }

      // Add electrical buses
      for (const auto& busdata : data.bus)
      {
        BusBase<ScalarT, IdxT>* bus = BusFactory<ScalarT, IdxT>::create(busdata, signal_nodes_);
        addBus(bus);
      }

      // A repeated ID keeps the first bus. verify() reports the duplicate.
      for (auto* bus : external_buses)
      {
        if (external_buses_.emplace(bus->busID(), bus).second)
        {
          ordered_external_buses_.push_back(bus);
        }
      }

      // TODO: find a way to replace the use of this in bus port connection that
      //       does not involve externalizing the loop into the system model
      const auto lookup_bus = [this](IdxT bus_id)
      { return getBus(bus_id); };

      // Add REGCA converters
      for (const auto& regcadata : data.regca)
      {
        auto* regca = new Regca<ScalarT, IdxT>(regcadata);
        addComponent(regca, regcadata.label());
        regca->getBusPorts().connect(regcadata, lookup_bus);

        regca->getPorts().connect(regcadata, signal_nodes_);
      }

      // Add CBEST converters
      for (const auto& cbestdata : data.cbest)
      {
        auto* cbest = new Cbest<ScalarT, IdxT>(cbestdata);
        addComponent(cbest, cbestdata.label());
        cbest->getBusPorts().connect(cbestdata, lookup_bus);
        cbest->getPorts().connect(cbestdata, signal_nodes_);
      }

      // Add CHSVCT converters
      for (const auto& chsvctdata : data.chsvct)
      {
        auto* chsvct = new Chsvct<ScalarT, IdxT>(chsvctdata);
        addComponent(chsvct, chsvctdata.label());
        chsvct->getBusPorts().connect(chsvctdata, lookup_bus);
        chsvct->getPorts().connect(chsvctdata, signal_nodes_);
      }

      // Add CIMTR1 converters
      for (const auto& cimtr1data : data.cimtr1)
      {
        auto* cimtr1 = new Cimtr1<ScalarT, IdxT>(cimtr1data);
        addComponent(cimtr1, cimtr1data.label());
        cimtr1->getBusPorts().connect(cimtr1data, lookup_bus);
        cimtr1->getPorts().connect(cimtr1data, signal_nodes_);
      }

      // Add CIMTR3 converters
      for (const auto& cimtr3data : data.cimtr3)
      {
        auto* cimtr3 = new Cimtr3<ScalarT, IdxT>(cimtr3data);
        addComponent(cimtr3, cimtr3data.label());
        cimtr3->getBusPorts().connect(cimtr3data, lookup_bus);
        cimtr3->getPorts().connect(cimtr3data, signal_nodes_);
      }

      // Add CSTATT converters
      for (const auto& cstattdata : data.cstatt)
      {
        auto* cstatt = new Cstatt<ScalarT, IdxT>(cstattdata);
        addComponent(cstatt, cstattdata.label());
        cstatt->getBusPorts().connect(cstattdata, lookup_bus);
        cstatt->getPorts().connect(cstattdata, signal_nodes_);
      }

      // Add CSVGN1 converters
      for (const auto& csvgn1data : data.csvgn1)
      {
        auto* csvgn1 = new Csvgn1<ScalarT, IdxT>(csvgn1data);
        addComponent(csvgn1, csvgn1data.label());
        csvgn1->getBusPorts().connect(csvgn1data, lookup_bus);
        csvgn1->getPorts().connect(csvgn1data, signal_nodes_);
      }

      // Add CSVGN3 converters
      for (const auto& csvgn3data : data.csvgn3)
      {
        auto* csvgn3 = new Csvgn3<ScalarT, IdxT>(csvgn3data);
        addComponent(csvgn3, csvgn3data.label());
        csvgn3->getBusPorts().connect(csvgn3data, lookup_bus);
        csvgn3->getPorts().connect(csvgn3data, signal_nodes_);
      }

      // Add CSVGN5 converters
      for (const auto& csvgn5data : data.csvgn5)
      {
        auto* csvgn5 = new Csvgn5<ScalarT, IdxT>(csvgn5data);
        addComponent(csvgn5, csvgn5data.label());
        csvgn5->getBusPorts().connect(csvgn5data, lookup_bus);
        csvgn5->getPorts().connect(csvgn5data, signal_nodes_);
      }

      // Add CSVGN6 converters
      for (const auto& csvgn6data : data.csvgn6)
      {
        auto* csvgn6 = new Csvgn6<ScalarT, IdxT>(csvgn6data);
        addComponent(csvgn6, csvgn6data.label());
        csvgn6->getBusPorts().connect(csvgn6data, lookup_bus);
        csvgn6->getPorts().connect(csvgn6data, signal_nodes_);
      }

      // Add DERA converters
      for (const auto& deradata : data.dera)
      {
        auto* dera = new Dera<ScalarT, IdxT>(deradata);
        addComponent(dera, deradata.label());
        dera->getBusPorts().connect(deradata, lookup_bus);
        dera->getPorts().connect(deradata, signal_nodes_);
      }

      // Add DGPV converters
      for (const auto& dgpvdata : data.dgpv)
      {
        auto* dgpv = new Dgpv<ScalarT, IdxT>(dgpvdata);
        addComponent(dgpv, dgpvdata.label());
        dgpv->getBusPorts().connect(dgpvdata, lookup_bus);
        dgpv->getPorts().connect(dgpvdata, signal_nodes_);
      }

      // Add GENIND converters
      for (const auto& geninddata : data.genind)
      {
        auto* genind = new Genind<ScalarT, IdxT>(geninddata);
        addComponent(genind, geninddata.label());
        genind->getBusPorts().connect(geninddata, lookup_bus);
        genind->getPorts().connect(geninddata, signal_nodes_);
      }

      // Add GENWRI converters
      for (const auto& genwridata : data.genwri)
      {
        auto* genwri = new Genwri<ScalarT, IdxT>(genwridata);
        addComponent(genwri, genwridata.label());
        genwri->getBusPorts().connect(genwridata, lookup_bus);
        genwri->getPorts().connect(genwridata, signal_nodes_);
      }

      // Add GEWTG converters
      for (const auto& gewtgdata : data.gewtg)
      {
        auto* gewtg = new Gewtg<ScalarT, IdxT>(gewtgdata);
        addComponent(gewtg, gewtgdata.label());
        gewtg->getBusPorts().connect(gewtgdata, lookup_bus);
        gewtg->getPorts().connect(gewtgdata, signal_nodes_);
      }

      // Add PV1G converters
      for (const auto& pv1gdata : data.pv1g)
      {
        auto* pv1g = new Pv1g<ScalarT, IdxT>(pv1gdata);
        addComponent(pv1g, pv1gdata.label());
        pv1g->getBusPorts().connect(pv1gdata, lookup_bus);
        pv1g->getPorts().connect(pv1gdata, signal_nodes_);
      }

      // Add PVD1 converters
      for (const auto& pvd1data : data.pvd1)
      {
        auto* pvd1 = new Pvd1<ScalarT, IdxT>(pvd1data);
        addComponent(pvd1, pvd1data.label());
        pvd1->getBusPorts().connect(pvd1data, lookup_bus);
        pvd1->getPorts().connect(pvd1data, signal_nodes_);
      }

      // Add REGCB converters
      for (const auto& regcbdata : data.regcb)
      {
        auto* regcb = new Regcb<ScalarT, IdxT>(regcbdata);
        addComponent(regcb, regcbdata.label());
        regcb->getBusPorts().connect(regcbdata, lookup_bus);
        regcb->getPorts().connect(regcbdata, signal_nodes_);
      }

      // Add REGCC converters
      for (const auto& regccdata : data.regcc)
      {
        auto* regcc = new Regcc<ScalarT, IdxT>(regccdata);
        addComponent(regcc, regccdata.label());
        regcc->getBusPorts().connect(regccdata, lookup_bus);
        regcc->getPorts().connect(regccdata, signal_nodes_);
      }

      // Add REGFMA1 converters
      for (const auto& regfma1data : data.regfma1)
      {
        auto* regfma1 = new Regfma1<ScalarT, IdxT>(regfma1data);
        addComponent(regfma1, regfma1data.label());
        regfma1->getBusPorts().connect(regfma1data, lookup_bus);
        regfma1->getPorts().connect(regfma1data, signal_nodes_);
      }

      // Add REGFMB1 converters
      for (const auto& regfmb1data : data.regfmb1)
      {
        auto* regfmb1 = new Regfmb1<ScalarT, IdxT>(regfmb1data);
        addComponent(regfmb1, regfmb1data.label());
        regfmb1->getBusPorts().connect(regfmb1data, lookup_bus);
        regfmb1->getPorts().connect(regfmb1data, signal_nodes_);
      }

      // Add REGFMC1 converters
      for (const auto& regfmc1data : data.regfmc1)
      {
        auto* regfmc1 = new Regfmc1<ScalarT, IdxT>(regfmc1data);
        addComponent(regfmc1, regfmc1data.label());
        regfmc1->getBusPorts().connect(regfmc1data, lookup_bus);
        regfmc1->getPorts().connect(regfmc1data, signal_nodes_);
      }

      // Add STCON converters
      for (const auto& stcondata : data.stcon)
      {
        auto* stcon = new Stcon<ScalarT, IdxT>(stcondata);
        addComponent(stcon, stcondata.label());
        stcon->getBusPorts().connect(stcondata, lookup_bus);
        stcon->getPorts().connect(stcondata, signal_nodes_);
      }

      // Add SVCWSC converters
      for (const auto& svcwscdata : data.svcwsc)
      {
        auto* svcwsc = new Svcwsc<ScalarT, IdxT>(svcwscdata);
        addComponent(svcwsc, svcwscdata.label());
        svcwsc->getBusPorts().connect(svcwscdata, lookup_bus);
        svcwsc->getPorts().connect(svcwscdata, signal_nodes_);
      }

      // Add SVSMO1 converters
      for (const auto& svsmo1data : data.svsmo1)
      {
        auto* svsmo1 = new Svsmo1<ScalarT, IdxT>(svsmo1data);
        addComponent(svsmo1, svsmo1data.label());
        svsmo1->getBusPorts().connect(svsmo1data, lookup_bus);
        svsmo1->getPorts().connect(svsmo1data, signal_nodes_);
      }

      // Add SVSMO3 converters
      for (const auto& svsmo3data : data.svsmo3)
      {
        auto* svsmo3 = new Svsmo3<ScalarT, IdxT>(svsmo3data);
        addComponent(svsmo3, svsmo3data.label());
        svsmo3->getBusPorts().connect(svsmo3data, lookup_bus);
        svsmo3->getPorts().connect(svsmo3data, signal_nodes_);
      }

      // Add VHVDC1 converters
      for (const auto& vhvdc1data : data.vhvdc1)
      {
        auto* vhvdc1 = new Vhvdc1<ScalarT, IdxT>(vhvdc1data);
        addComponent(vhvdc1, vhvdc1data.label());
        vhvdc1->getBusPorts().connect(vhvdc1data, lookup_bus);
        vhvdc1->getPorts().connect(vhvdc1data, signal_nodes_);
      }

      // Add VHVDC2 converters
      for (const auto& vhvdc2data : data.vhvdc2)
      {
        auto* vhvdc2 = new Vhvdc2<ScalarT, IdxT>(vhvdc2data);
        addComponent(vhvdc2, vhvdc2data.label());
        vhvdc2->getBusPorts().connect(vhvdc2data, lookup_bus);
        vhvdc2->getPorts().connect(vhvdc2data, signal_nodes_);
      }

      // Add VSCDCT converters
      for (const auto& vscdctdata : data.vscdct)
      {
        auto* vscdct = new Vscdct<ScalarT, IdxT>(vscdctdata);
        addComponent(vscdct, vscdctdata.label());
        vscdct->getBusPorts().connect(vscdctdata, lookup_bus);
        vscdct->getPorts().connect(vscdctdata, signal_nodes_);
      }

      // Add VWSCC converters
      for (const auto& vwsccdata : data.vwscc)
      {
        auto* vwscc = new Vwscc<ScalarT, IdxT>(vwsccdata);
        addComponent(vwscc, vwsccdata.label());
        vwscc->getBusPorts().connect(vwsccdata, lookup_bus);
        vwscc->getPorts().connect(vwsccdata, signal_nodes_);
      }

      // Add WT1G converters
      for (const auto& wt1gdata : data.wt1g)
      {
        auto* wt1g = new Wt1g<ScalarT, IdxT>(wt1gdata);
        addComponent(wt1g, wt1gdata.label());
        wt1g->getBusPorts().connect(wt1gdata, lookup_bus);
        wt1g->getPorts().connect(wt1gdata, signal_nodes_);
      }

      // Add WT1G1 converters
      for (const auto& wt1g1data : data.wt1g1)
      {
        auto* wt1g1 = new Wt1g1<ScalarT, IdxT>(wt1g1data);
        addComponent(wt1g1, wt1g1data.label());
        wt1g1->getBusPorts().connect(wt1g1data, lookup_bus);
        wt1g1->getPorts().connect(wt1g1data, signal_nodes_);
      }

      // Add WT2G converters
      for (const auto& wt2gdata : data.wt2g)
      {
        auto* wt2g = new Wt2g<ScalarT, IdxT>(wt2gdata);
        addComponent(wt2g, wt2gdata.label());
        wt2g->getBusPorts().connect(wt2gdata, lookup_bus);
        wt2g->getPorts().connect(wt2gdata, signal_nodes_);
      }

      // Add WT2G1 converters
      for (const auto& wt2g1data : data.wt2g1)
      {
        auto* wt2g1 = new Wt2g1<ScalarT, IdxT>(wt2g1data);
        addComponent(wt2g1, wt2g1data.label());
        wt2g1->getBusPorts().connect(wt2g1data, lookup_bus);
        wt2g1->getPorts().connect(wt2g1data, signal_nodes_);
      }

      // Add WT3G converters
      for (const auto& wt3gdata : data.wt3g)
      {
        auto* wt3g = new Wt3g<ScalarT, IdxT>(wt3gdata);
        addComponent(wt3g, wt3gdata.label());
        wt3g->getBusPorts().connect(wt3gdata, lookup_bus);
        wt3g->getPorts().connect(wt3gdata, signal_nodes_);
      }

      // Add WT3G1 converters
      for (const auto& wt3g1data : data.wt3g1)
      {
        auto* wt3g1 = new Wt3g1<ScalarT, IdxT>(wt3g1data);
        addComponent(wt3g1, wt3g1data.label());
        wt3g1->getBusPorts().connect(wt3g1data, lookup_bus);
        wt3g1->getPorts().connect(wt3g1data, signal_nodes_);
      }

      // Add WT3G2 converters
      for (const auto& wt3g2data : data.wt3g2)
      {
        auto* wt3g2 = new Wt3g2<ScalarT, IdxT>(wt3g2data);
        addComponent(wt3g2, wt3g2data.label());
        wt3g2->getBusPorts().connect(wt3g2data, lookup_bus);
        wt3g2->getPorts().connect(wt3g2data, signal_nodes_);
      }

      // Add WT4G converters
      for (const auto& wt4gdata : data.wt4g)
      {
        auto* wt4g = new Wt4g<ScalarT, IdxT>(wt4gdata);
        addComponent(wt4g, wt4gdata.label());
        wt4g->getBusPorts().connect(wt4gdata, lookup_bus);
        wt4g->getPorts().connect(wt4gdata, signal_nodes_);
      }

      // Add WT4G1 converters
      for (const auto& wt4g1data : data.wt4g1)
      {
        auto* wt4g1 = new Wt4g1<ScalarT, IdxT>(wt4g1data);
        addComponent(wt4g1, wt4g1data.label());
        wt4g1->getBusPorts().connect(wt4g1data, lookup_bus);
        wt4g1->getPorts().connect(wt4g1data, signal_nodes_);
      }

      // Add branches
      for (const auto& branchdata : data.branch)
      {
        auto* branch = new BranchT(branchdata);
        addComponent(branch, branchdata.label());
        branch->getBusPorts().connect(branchdata, lookup_bus);
      }

      // Add loads
      /// @todo Add loads to JSON parser
      for (const auto& loaddata : data.loadz)
      {
        auto* load = new LoadZ<ScalarT, IdxT>(loaddata);
        addComponent(load, loaddata.label());
        load->getBusPorts().connect(loaddata, lookup_bus);
      }

      // Add zip loads
      /// @todo Add zip loads to JSON parser
      for (const auto& loadzipdata : data.loadzip)
      {
        auto* loadzip = new LoadZIP<ScalarT, IdxT>(loadzipdata);
        addComponent(loadzip, loadzipdata.label());
        loadzip->getBusPorts().connect(loadzipdata, lookup_bus);
      }

      // Add BPAINDUCTIONMOTORI loads
      for (const auto& bpainductionmotoridata : data.bpainductionmotori)
      {
        auto* bpainductionmotori = new Bpainductionmotori<ScalarT, IdxT>(bpainductionmotoridata);
        addComponent(bpainductionmotori, bpainductionmotoridata.label());
        bpainductionmotori->getBusPorts().connect(bpainductionmotoridata, lookup_bus);
      }

      // Add BPATYPELA loads
      for (const auto& bpatypeladata : data.bpatypela)
      {
        auto* bpatypela = new Bpatypela<ScalarT, IdxT>(bpatypeladata);
        addComponent(bpatypela, bpatypeladata.label());
        bpatypela->getBusPorts().connect(bpatypeladata, lookup_bus);
        bpatypela->getPorts().connect(bpatypeladata, signal_nodes_);
      }

      // Add BPATYPELB loads
      for (const auto& bpatypelbdata : data.bpatypelb)
      {
        auto* bpatypelb = new Bpatypelb<ScalarT, IdxT>(bpatypelbdata);
        addComponent(bpatypelb, bpatypelbdata.label());
        bpatypelb->getBusPorts().connect(bpatypelbdata, lookup_bus);
        bpatypelb->getPorts().connect(bpatypelbdata, signal_nodes_);
      }

      // Add CIM5 loads
      for (const auto& cim5data : data.cim5)
      {
        auto* cim5 = new Cim5<ScalarT, IdxT>(cim5data);
        addComponent(cim5, cim5data.label());
        cim5->getBusPorts().connect(cim5data, lookup_bus);
      }

      // Add CIM5PTR loads
      for (const auto& cim5ptrdata : data.cim5ptr)
      {
        auto* cim5ptr = new Cim5ptr<ScalarT, IdxT>(cim5ptrdata);
        addComponent(cim5ptr, cim5ptrdata.label());
        cim5ptr->getBusPorts().connect(cim5ptrdata, lookup_bus);
        cim5ptr->getPorts().connect(cim5ptrdata, signal_nodes_);
      }

      // Add CIM6 loads
      for (const auto& cim6data : data.cim6)
      {
        auto* cim6 = new Cim6<ScalarT, IdxT>(cim6data);
        addComponent(cim6, cim6data.label());
        cim6->getBusPorts().connect(cim6data, lookup_bus);
      }

      // Add CIMTR2 loads
      for (const auto& cimtr2data : data.cimtr2)
      {
        auto* cimtr2 = new Cimtr2<ScalarT, IdxT>(cimtr2data);
        addComponent(cimtr2, cimtr2data.label());
        cimtr2->getBusPorts().connect(cimtr2data, lookup_bus);
      }

      // Add CIMW loads
      for (const auto& cimwdata : data.cimw)
      {
        auto* cimw = new Cimw<ScalarT, IdxT>(cimwdata);
        addComponent(cimw, cimwdata.label());
        cimw->getBusPorts().connect(cimwdata, lookup_bus);
      }

      // Add CMLD loads
      for (const auto& cmlddata : data.cmld)
      {
        auto* cmld = new Cmld<ScalarT, IdxT>(cmlddata);
        addComponent(cmld, cmlddata.label());
        cmld->getBusPorts().connect(cmlddata, lookup_bus);
        cmld->getPorts().connect(cmlddata, signal_nodes_);
      }

      // Add CMPLDW loads
      for (const auto& cmpldwdata : data.cmpldw)
      {
        auto* cmpldw = new Cmpldw<ScalarT, IdxT>(cmpldwdata);
        addComponent(cmpldw, cmpldwdata.label());
        cmpldw->getBusPorts().connect(cmpldwdata, lookup_bus);
        cmpldw->getPorts().connect(cmpldwdata, signal_nodes_);
      }

      // Add CMPLDWNF loads
      for (const auto& cmpldwnfdata : data.cmpldwnf)
      {
        auto* cmpldwnf = new Cmpldwnf<ScalarT, IdxT>(cmpldwnfdata);
        addComponent(cmpldwnf, cmpldwnfdata.label());
        cmpldwnf->getBusPorts().connect(cmpldwnfdata, lookup_bus);
        cmpldwnf->getPorts().connect(cmpldwnfdata, signal_nodes_);
      }

      // Add DLIGHT loads
      for (const auto& dlightdata : data.dlight)
      {
        auto* dlight = new Dlight<ScalarT, IdxT>(dlightdata);
        addComponent(dlight, dlightdata.label());
        dlight->getBusPorts().connect(dlightdata, lookup_bus);
      }

      // Add EXTL loads
      for (const auto& extldata : data.extl)
      {
        auto* extl = new Extl<ScalarT, IdxT>(extldata);
        addComponent(extl, extldata.label());
        extl->getBusPorts().connect(extldata, lookup_bus);
      }

      // Add IEEL loads
      for (const auto& ieeldata : data.ieel)
      {
        auto* ieel = new Ieel<ScalarT, IdxT>(ieeldata);
        addComponent(ieel, ieeldata.label());
        ieel->getBusPorts().connect(ieeldata, lookup_bus);
        ieel->getPorts().connect(ieeldata, signal_nodes_);
      }

      // Add INDMOT1P loads
      for (const auto& indmot1pdata : data.indmot1p)
      {
        auto* indmot1p = new Indmot1p<ScalarT, IdxT>(indmot1pdata);
        addComponent(indmot1p, indmot1pdata.label());
        indmot1p->getBusPorts().connect(indmot1pdata, lookup_bus);
        indmot1p->getPorts().connect(indmot1pdata, signal_nodes_);
      }

      // Add INDMOT1PPTR loads
      for (const auto& indmot1pptrdata : data.indmot1pptr)
      {
        auto* indmot1pptr = new Indmot1pptr<ScalarT, IdxT>(indmot1pptrdata);
        addComponent(indmot1pptr, indmot1pptrdata.label());
        indmot1pptr->getBusPorts().connect(indmot1pptrdata, lookup_bus);
        indmot1pptr->getPorts().connect(indmot1pptrdata, signal_nodes_);
      }

      // Add INDMOT3PA loads
      for (const auto& indmot3padata : data.indmot3pa)
      {
        auto* indmot3pa = new Indmot3pa<ScalarT, IdxT>(indmot3padata);
        addComponent(indmot3pa, indmot3padata.label());
        indmot3pa->getBusPorts().connect(indmot3padata, lookup_bus);
        indmot3pa->getPorts().connect(indmot3padata, signal_nodes_);
      }

      // Add LD1PAC loads
      for (const auto& ld1pacdata : data.ld1pac)
      {
        auto* ld1pac = new Ld1pac<ScalarT, IdxT>(ld1pacdata);
        addComponent(ld1pac, ld1pacdata.label());
        ld1pac->getBusPorts().connect(ld1pacdata, lookup_bus);
        ld1pac->getPorts().connect(ld1pacdata, signal_nodes_);
      }

      // Add LDELEC loads
      for (const auto& ldelecdata : data.ldelec)
      {
        auto* ldelec = new Ldelec<ScalarT, IdxT>(ldelecdata);
        addComponent(ldelec, ldelecdata.label());
        ldelec->getBusPorts().connect(ldelecdata, lookup_bus);
      }

      // Add LDEV1 loads
      for (const auto& ldev1data : data.ldev1)
      {
        auto* ldev1 = new Ldev1<ScalarT, IdxT>(ldev1data);
        addComponent(ldev1, ldev1data.label());
        ldev1->getBusPorts().connect(ldev1data, lookup_bus);
        ldev1->getPorts().connect(ldev1data, signal_nodes_);
      }

      // Add LDFR loads
      for (const auto& ldfrdata : data.ldfr)
      {
        auto* ldfr = new Ldfr<ScalarT, IdxT>(ldfrdata);
        addComponent(ldfr, ldfrdata.label());
        ldfr->getBusPorts().connect(ldfrdata, lookup_bus);
        ldfr->getPorts().connect(ldfrdata, signal_nodes_);
      }

      // Add LDVFDA loads
      for (const auto& ldvfdadata : data.ldvfda)
      {
        auto* ldvfda = new Ldvfda<ScalarT, IdxT>(ldvfdadata);
        addComponent(ldvfda, ldvfdadata.label());
        ldvfda->getBusPorts().connect(ldvfdadata, lookup_bus);
      }

      // Add MOTOR1 loads
      for (const auto& motor1data : data.motor1)
      {
        auto* motor1 = new Motor1<ScalarT, IdxT>(motor1data);
        addComponent(motor1, motor1data.label());
        motor1->getBusPorts().connect(motor1data, lookup_bus);
      }

      // Add MOTORC loads
      for (const auto& motorcdata : data.motorc)
      {
        auto* motorc = new Motorc<ScalarT, IdxT>(motorcdata);
        addComponent(motorc, motorcdata.label());
        motorc->getBusPorts().connect(motorcdata, lookup_bus);
        motorc->getPorts().connect(motorcdata, signal_nodes_);
      }

      // Add MOTORCMP loads
      for (const auto& motorcmpdata : data.motorcmp)
      {
        auto* motorcmp = new Motorcmp<ScalarT, IdxT>(motorcmpdata);
        addComponent(motorcmp, motorcmpdata.label());
        motorcmp->getBusPorts().connect(motorcmpdata, lookup_bus);
      }

      // Add MOTORW loads
      for (const auto& motorwdata : data.motorw)
      {
        auto* motorw = new Motorw<ScalarT, IdxT>(motorwdata);
        addComponent(motorw, motorwdata.label());
        motorw->getBusPorts().connect(motorwdata, lookup_bus);
      }

      // Add MOTORX loads
      for (const auto& motorxdata : data.motorx)
      {
        auto* motorx = new Motorx<ScalarT, IdxT>(motorxdata);
        addComponent(motorx, motorxdata.label());
        motorx->getBusPorts().connect(motorxdata, lookup_bus);
      }

      // Add PERC1 loads
      for (const auto& perc1data : data.perc1)
      {
        auto* perc1 = new Perc1<ScalarT, IdxT>(perc1data);
        addComponent(perc1, perc1data.label());
        perc1->getBusPorts().connect(perc1data, lookup_bus);
        perc1->getPorts().connect(perc1data, signal_nodes_);
      }

      // Add PERC2 loads
      for (const auto& perc2data : data.perc2)
      {
        auto* perc2 = new Perc2<ScalarT, IdxT>(perc2data);
        addComponent(perc2, perc2data.label());
        perc2->getBusPorts().connect(perc2data, lookup_bus);
        perc2->getPorts().connect(perc2data, signal_nodes_);
      }

      // Add WSCC loads
      for (const auto& wsccdata : data.wscc)
      {
        auto* wscc = new Wscc<ScalarT, IdxT>(wsccdata);
        addComponent(wscc, wsccdata.label());
        wscc->getBusPorts().connect(wsccdata, lookup_bus);
        wscc->getPorts().connect(wsccdata, signal_nodes_);
      }

      // Add GENROU generators
      for (const auto& gendata : data.genrou)
      {
        auto* gen = new Genrou<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_nodes_);
      }

      // Add GENSAL generators
      for (const auto& gendata : data.gensal)
      {
        auto* gen = new Gensal<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_nodes_);
      }

      // Add classical generators
      for (const auto& gendata : data.genclassical)
      {
        auto* gen = new GenClassical<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_nodes_);
      }

      // Add GENPWFluxDecay machines
      for (const auto& genpwfluxdecaydata : data.genpwfluxdecay)
      {
        auto* genpwfluxdecay = new GenPwFluxDecay<ScalarT, IdxT>(genpwfluxdecaydata);
        addComponent(genpwfluxdecay, genpwfluxdecaydata.label());
        genpwfluxdecay->getBusPorts().connect(genpwfluxdecaydata, lookup_bus);
        genpwfluxdecay->getPorts().connect(genpwfluxdecaydata, signal_nodes_);
      }

      // Add GENPWTwoAxis machines
      for (const auto& genpwtwoaxisdata : data.genpwtwoaxis)
      {
        auto* genpwtwoaxis = new GenPwTwoAxis<ScalarT, IdxT>(genpwtwoaxisdata);
        addComponent(genpwtwoaxis, genpwtwoaxisdata.label());
        genpwtwoaxis->getBusPorts().connect(genpwtwoaxisdata, lookup_bus);
        genpwtwoaxis->getPorts().connect(genpwtwoaxisdata, signal_nodes_);
      }

      // Add GENQEC machines
      for (const auto& genqecdata : data.genqec)
      {
        auto* genqec = new Genqec<ScalarT, IdxT>(genqecdata);
        addComponent(genqec, genqecdata.label());
        genqec->getBusPorts().connect(genqecdata, lookup_bus);
        genqec->getPorts().connect(genqecdata, signal_nodes_);
      }

      // Add GENQEJ machines
      for (const auto& genqejdata : data.genqej)
      {
        auto* genqej = new Genqej<ScalarT, IdxT>(genqejdata);
        addComponent(genqej, genqejdata.label());
        genqej->getBusPorts().connect(genqejdata, lookup_bus);
        genqej->getPorts().connect(genqejdata, signal_nodes_);
      }

      // Add GENROE machines
      for (const auto& genroedata : data.genroe)
      {
        auto* genroe = new Genroe<ScalarT, IdxT>(genroedata);
        addComponent(genroe, genroedata.label());
        genroe->getBusPorts().connect(genroedata, lookup_bus);
        genroe->getPorts().connect(genroedata, signal_nodes_);
      }

      // Add GENSAE machines
      for (const auto& gensaedata : data.gensae)
      {
        auto* gensae = new Gensae<ScalarT, IdxT>(gensaedata);
        addComponent(gensae, gensaedata.label());
        gensae->getBusPorts().connect(gensaedata, lookup_bus);
        gensae->getPorts().connect(gensaedata, signal_nodes_);
      }

      // Add GENTPF machines
      for (const auto& gentpfdata : data.gentpf)
      {
        auto* gentpf = new Gentpf<ScalarT, IdxT>(gentpfdata);
        addComponent(gentpf, gentpfdata.label());
        gentpf->getBusPorts().connect(gentpfdata, lookup_bus);
        gentpf->getPorts().connect(gentpfdata, signal_nodes_);
      }

      // Add GENTPJ machines
      for (const auto& gentpjdata : data.gentpj)
      {
        auto* gentpj = new Gentpj<ScalarT, IdxT>(gentpjdata);
        addComponent(gentpj, gentpjdata.label());
        gentpj->getBusPorts().connect(gentpjdata, lookup_bus);
        gentpj->getPorts().connect(gentpjdata, signal_nodes_);
      }

      // Add GENTRA machines
      for (const auto& gentradata : data.gentra)
      {
        auto* gentra = new Gentra<ScalarT, IdxT>(gentradata);
        addComponent(gentra, gentradata.label());
        gentra->getBusPorts().connect(gentradata, lookup_bus);
        gentra->getPorts().connect(gentradata, signal_nodes_);
      }

      for (const auto& reecbdata : data.reecb)
      {
        auto* reecb = new Reecb<ScalarT, IdxT>(reecbdata);
        addComponent(reecb, reecbdata.label());
        reecb->getBusPorts().connect(reecbdata, lookup_bus);

        reecb->getPorts().connect(reecbdata, signal_nodes_);
      }

      // Add WTDTA1 governors
      for (const auto& wtdta1data : data.wtdta1)
      {
        auto* wtdta1 = new Wtdta1<ScalarT, IdxT>(wtdta1data);
        addComponent(wtdta1, wtdta1data.label());
        wtdta1->getPorts().connect(wtdta1data, signal_nodes_);
      }

      // Add WTGTA governors
      for (const auto& wtgtadata : data.wtgta)
      {
        auto* wtgta = new Wtgta<ScalarT, IdxT>(wtgtadata);
        addComponent(wtgta, wtgtadata.label());
        wtgta->getPorts().connect(wtgtadata, signal_nodes_);
      }

      // Add WTGTB governors
      for (const auto& wtgtbdata : data.wtgtb)
      {
        auto* wtgtb = new Wtgtb<ScalarT, IdxT>(wtgtbdata);
        addComponent(wtgtb, wtgtbdata.label());
        wtgtb->getPorts().connect(wtgtbdata, signal_nodes_);
      }

      // Add WTGARA controllers
      for (const auto& wtgaradata : data.wtgara)
      {
        auto* wtgara = new Wtgara<ScalarT, IdxT>(wtgaradata);
        addComponent(wtgara, wtgaradata.label());
        wtgara->getPorts().connect(wtgaradata, signal_nodes_);
      }

      // Add WTGTRQA controllers
      for (const auto& wtgtrqadata : data.wtgtrqa)
      {
        auto* wtgtrqa = new Wtgtrqa<ScalarT, IdxT>(wtgtrqadata);
        addComponent(wtgtrqa, wtgtrqadata.label());
        wtgtrqa->getPorts().connect(wtgtrqadata, signal_nodes_);
      }

      // Add WTGPTA controllers
      for (const auto& wtgptadata : data.wtgpta)
      {
        auto* wtgpta = new Wtgpta<ScalarT, IdxT>(wtgptadata);
        addComponent(wtgpta, wtgptadata.label());
        wtgpta->getPorts().connect(wtgptadata, signal_nodes_);
      }

      // Add WTGPTB controllers
      for (const auto& wtgptbdata : data.wtgptb)
      {
        auto* wtgptb = new Wtgptb<ScalarT, IdxT>(wtgptbdata);
        addComponent(wtgptb, wtgptbdata.label());
        wtgptb->getPorts().connect(wtgptbdata, signal_nodes_);
      }

      // Add WT2E controllers
      for (const auto& wt2edata : data.wt2e)
      {
        auto* wt2e = new Wt2e<ScalarT, IdxT>(wt2edata);
        addComponent(wt2e, wt2edata.label());
        wt2e->getPorts().connect(wt2edata, signal_nodes_);
      }

      // Add WT2E1 controllers
      for (const auto& wt2e1data : data.wt2e1)
      {
        auto* wt2e1 = new Wt2e1<ScalarT, IdxT>(wt2e1data);
        addComponent(wt2e1, wt2e1data.label());
        wt2e1->getPorts().connect(wt2e1data, signal_nodes_);
      }

      // Add WT1T governors
      for (const auto& wt1tdata : data.wt1t)
      {
        auto* wt1t = new Wt1t<ScalarT, IdxT>(wt1tdata);
        addComponent(wt1t, wt1tdata.label());
        wt1t->getPorts().connect(wt1tdata, signal_nodes_);
      }

      // Add WT12T1 governors
      for (const auto& wt12t1data : data.wt12t1)
      {
        auto* wt12t1 = new Wt12t1<ScalarT, IdxT>(wt12t1data);
        addComponent(wt12t1, wt12t1data.label());
        wt12t1->getPorts().connect(wt12t1data, signal_nodes_);
      }

      // Add WT2P controllers
      for (const auto& wt2pdata : data.wt2p)
      {
        auto* wt2p = new Wt2p<ScalarT, IdxT>(wt2pdata);
        addComponent(wt2p, wt2pdata.label());
        wt2p->getPorts().connect(wt2pdata, signal_nodes_);
      }

      // Add WT12A1 controllers
      for (const auto& wt12a1data : data.wt12a1)
      {
        auto* wt12a1 = new Wt12a1<ScalarT, IdxT>(wt12a1data);
        addComponent(wt12a1, wt12a1data.label());
        wt12a1->getPorts().connect(wt12a1data, signal_nodes_);
      }

      // Add WT3E1 controllers
      for (const auto& wt3e1data : data.wt3e1)
      {
        auto* wt3e1 = new Wt3e1<ScalarT, IdxT>(wt3e1data);
        addComponent(wt3e1, wt3e1data.label());
        wt3e1->getBusPorts().connect(wt3e1data, lookup_bus);
        wt3e1->getPorts().connect(wt3e1data, signal_nodes_);
      }

      // Add WT4E controllers
      for (const auto& wt4edata : data.wt4e)
      {
        auto* wt4e = new Wt4e<ScalarT, IdxT>(wt4edata);
        addComponent(wt4e, wt4edata.label());
        wt4e->getBusPorts().connect(wt4edata, lookup_bus);
        wt4e->getPorts().connect(wt4edata, signal_nodes_);
      }

      // Add WT4E1 controllers
      for (const auto& wt4e1data : data.wt4e1)
      {
        auto* wt4e1 = new Wt4e1<ScalarT, IdxT>(wt4e1data);
        addComponent(wt4e1, wt4e1data.label());
        wt4e1->getBusPorts().connect(wt4e1data, lookup_bus);
        wt4e1->getPorts().connect(wt4e1data, signal_nodes_);
      }

      // Add EXWTG1 controllers
      for (const auto& exwtg1data : data.exwtg1)
      {
        auto* exwtg1 = new Exwtg1<ScalarT, IdxT>(exwtg1data);
        addComponent(exwtg1, exwtg1data.label());
        exwtg1->getPorts().connect(exwtg1data, signal_nodes_);
      }

      // Add EXWTGE controllers
      for (const auto& exwtgedata : data.exwtge)
      {
        auto* exwtge = new Exwtge<ScalarT, IdxT>(exwtgedata);
        addComponent(exwtge, exwtgedata.label());
        exwtge->getBusPorts().connect(exwtgedata, lookup_bus);
        exwtge->getPorts().connect(exwtgedata, signal_nodes_);
      }

      // Add EWTGFC controllers
      for (const auto& ewtgfcdata : data.ewtgfc)
      {
        auto* ewtgfc = new Ewtgfc<ScalarT, IdxT>(ewtgfcdata);
        addComponent(ewtgfc, ewtgfcdata.label());
        ewtgfc->getBusPorts().connect(ewtgfcdata, lookup_bus);
        ewtgfc->getPorts().connect(ewtgfcdata, signal_nodes_);
      }

      // Add WNDTGE governors
      for (const auto& wndtgedata : data.wndtge)
      {
        auto* wndtge = new Wndtge<ScalarT, IdxT>(wndtgedata);
        addComponent(wndtge, wndtgedata.label());
        wndtge->getPorts().connect(wndtgedata, signal_nodes_);
      }

      // Add WNDTRB governors
      for (const auto& wndtrbdata : data.wndtrb)
      {
        auto* wndtrb = new Wndtrb<ScalarT, IdxT>(wndtrbdata);
        addComponent(wndtrb, wndtrbdata.label());
        wndtrb->getPorts().connect(wndtrbdata, signal_nodes_);
      }

      // Add WT3T governors
      for (const auto& wt3tdata : data.wt3t)
      {
        auto* wt3t = new Wt3t<ScalarT, IdxT>(wt3tdata);
        addComponent(wt3t, wt3tdata.label());
        wt3t->getPorts().connect(wt3tdata, signal_nodes_);
      }

      // Add WT3T1 governors
      for (const auto& wt3t1data : data.wt3t1)
      {
        auto* wt3t1 = new Wt3t1<ScalarT, IdxT>(wt3t1data);
        addComponent(wt3t1, wt3t1data.label());
        wt3t1->getPorts().connect(wt3t1data, signal_nodes_);
      }

      // Add WT3P1 controllers
      for (const auto& wt3p1data : data.wt3p1)
      {
        auto* wt3p1 = new Wt3p1<ScalarT, IdxT>(wt3p1data);
        addComponent(wt3p1, wt3p1data.label());
        wt3p1->getPorts().connect(wt3p1data, signal_nodes_);
      }

      // Add WT4T governors
      for (const auto& wt4tdata : data.wt4t)
      {
        auto* wt4t = new Wt4t<ScalarT, IdxT>(wt4tdata);
        addComponent(wt4t, wt4tdata.label());
        wt4t->getPorts().connect(wt4tdata, signal_nodes_);
      }

      // Add PV1E controllers
      for (const auto& pv1edata : data.pv1e)
      {
        auto* pv1e = new Pv1e<ScalarT, IdxT>(pv1edata);
        addComponent(pv1e, pv1edata.label());
        pv1e->getBusPorts().connect(pv1edata, lookup_bus);
        pv1e->getPorts().connect(pv1edata, signal_nodes_);
      }

      // Add REECA controllers
      for (const auto& reecadata : data.reeca)
      {
        auto* reeca = new Reeca<ScalarT, IdxT>(reecadata);
        addComponent(reeca, reecadata.label());
        reeca->getBusPorts().connect(reecadata, lookup_bus);
        reeca->getPorts().connect(reecadata, signal_nodes_);
      }

      // Add REECC controllers
      for (const auto& reeccdata : data.reecc)
      {
        auto* reecc = new Reecc<ScalarT, IdxT>(reeccdata);
        addComponent(reecc, reeccdata.label());
        reecc->getBusPorts().connect(reeccdata, lookup_bus);
        reecc->getPorts().connect(reeccdata, signal_nodes_);
      }

      // Add REECD controllers
      for (const auto& reecddata : data.reecd)
      {
        auto* reecd = new Reecd<ScalarT, IdxT>(reecddata);
        addComponent(reecd, reecddata.label());
        reecd->getBusPorts().connect(reecddata, lookup_bus);
        reecd->getPorts().connect(reecddata, signal_nodes_);
      }

      // Add REECE controllers
      for (const auto& reecedata : data.reece)
      {
        auto* reece = new Reece<ScalarT, IdxT>(reecedata);
        addComponent(reece, reecedata.label());
        reece->getBusPorts().connect(reecedata, lookup_bus);
        reece->getPorts().connect(reecedata, signal_nodes_);
      }

      // Add Tgov1 governors
      for (const auto& govdata : data.gov)
      {
        auto* gov = new Tgov1<ScalarT, IdxT>(govdata);
        addComponent(gov, govdata.label());

        gov->getPorts().connect(govdata, signal_nodes_);
      }

      // Add GASTPTI governors
      for (const auto& gastptidata : data.gastpti)
      {
        auto* gastpti = new GastPti<ScalarT, IdxT>(gastptidata);
        addComponent(gastpti, gastptidata.label());

        gastpti->getPorts().connect(gastptidata, signal_nodes_);
      }

      // Add HYGOV governors
      for (const auto& hygovdata : data.hygov)
      {
        auto* hygov = new Hygov<ScalarT, IdxT>(hygovdata);
        addComponent(hygov, hygovdata.label());

        hygov->getPorts().connect(hygovdata, signal_nodes_);
      }

      // Add BBGOV1 governors
      for (const auto& bbgov1data : data.bbgov1)
      {
        auto* bbgov1 = new Bbgov1<ScalarT, IdxT>(bbgov1data);
        addComponent(bbgov1, bbgov1data.label());
        bbgov1->getPorts().connect(bbgov1data, signal_nodes_);
      }

      // Add BPAGG governors
      for (const auto& bpaggdata : data.bpagg)
      {
        auto* bpagg = new Bpagg<ScalarT, IdxT>(bpaggdata);
        addComponent(bpagg, bpaggdata.label());
        bpagg->getPorts().connect(bpaggdata, signal_nodes_);
      }

      // Add BPAGH governors
      for (const auto& bpaghdata : data.bpagh)
      {
        auto* bpagh = new Bpagh<ScalarT, IdxT>(bpaghdata);
        addComponent(bpagh, bpaghdata.label());
        bpagh->getPorts().connect(bpaghdata, signal_nodes_);
      }

      // Add BPAGSTA governors
      for (const auto& bpagstadata : data.bpagsta)
      {
        auto* bpagsta = new Bpagsta<ScalarT, IdxT>(bpagstadata);
        addComponent(bpagsta, bpagstadata.label());
        bpagsta->getPorts().connect(bpagstadata, signal_nodes_);
      }

      // Add BPAGSTB governors
      for (const auto& bpagstbdata : data.bpagstb)
      {
        auto* bpagstb = new Bpagstb<ScalarT, IdxT>(bpagstbdata);
        addComponent(bpagstb, bpagstbdata.label());
        bpagstb->getPorts().connect(bpagstbdata, signal_nodes_);
      }

      // Add BPAGSTC governors
      for (const auto& bpagstcdata : data.bpagstc)
      {
        auto* bpagstc = new Bpagstc<ScalarT, IdxT>(bpagstcdata);
        addComponent(bpagstc, bpagstcdata.label());
        bpagstc->getPorts().connect(bpagstcdata, signal_nodes_);
      }

      // Add BPAGWTW governors
      for (const auto& bpagwtwdata : data.bpagwtw)
      {
        auto* bpagwtw = new Bpagwtw<ScalarT, IdxT>(bpagwtwdata);
        addComponent(bpagwtw, bpagwtwdata.label());
        bpagwtw->getPorts().connect(bpagwtwdata, signal_nodes_);
      }

      // Add CCBT1 governors
      for (const auto& ccbt1data : data.ccbt1)
      {
        auto* ccbt1 = new Ccbt1<ScalarT, IdxT>(ccbt1data);
        addComponent(ccbt1, ccbt1data.label());
        ccbt1->getPorts().connect(ccbt1data, signal_nodes_);
      }

      // Add CRCMGV governors
      for (const auto& crcmgvdata : data.crcmgv)
      {
        auto* crcmgv = new Crcmgv<ScalarT, IdxT>(crcmgvdata);
        addComponent(crcmgv, crcmgvdata.label());
        crcmgv->getBusPorts().connect(crcmgvdata, lookup_bus);
        crcmgv->getPorts().connect(crcmgvdata, signal_nodes_);
      }

      // Add DEGOV governors
      for (const auto& degovdata : data.degov)
      {
        auto* degov = new Degov<ScalarT, IdxT>(degovdata);
        addComponent(degov, degovdata.label());
        degov->getPorts().connect(degovdata, signal_nodes_);
      }

      // Add DEGOV1 governors
      for (const auto& degov1data : data.degov1)
      {
        auto* degov1 = new Degov1<ScalarT, IdxT>(degov1data);
        addComponent(degov1, degov1data.label());
        degov1->getPorts().connect(degov1data, signal_nodes_);
      }

      // Add G2WSCC governors
      for (const auto& g2wsccdata : data.g2wscc)
      {
        auto* g2wscc = new G2wscc<ScalarT, IdxT>(g2wsccdata);
        addComponent(g2wscc, g2wsccdata.label());
        g2wscc->getPorts().connect(g2wsccdata, signal_nodes_);
      }

      // Add GAST2A governors
      for (const auto& gast2adata : data.gast2a)
      {
        auto* gast2a = new Gast2a<ScalarT, IdxT>(gast2adata);
        addComponent(gast2a, gast2adata.label());
        gast2a->getPorts().connect(gast2adata, signal_nodes_);
      }

      // Add GAST2AAIR governors
      for (const auto& gast2aairdata : data.gast2aair)
      {
        auto* gast2aair = new Gast2aair<ScalarT, IdxT>(gast2aairdata);
        addComponent(gast2aair, gast2aairdata.label());
        gast2aair->getPorts().connect(gast2aairdata, signal_nodes_);
      }

      // Add GASTD governors
      for (const auto& gastddata : data.gastd)
      {
        auto* gastd = new Gastd<ScalarT, IdxT>(gastddata);
        addComponent(gastd, gastddata.label());
        gastd->getPorts().connect(gastddata, signal_nodes_);
      }

      // Add GASTGE governors
      for (const auto& gastgedata : data.gastge)
      {
        auto* gastge = new Gastge<ScalarT, IdxT>(gastgedata);
        addComponent(gastge, gastgedata.label());
        gastge->getPorts().connect(gastgedata, signal_nodes_);
      }

      // Add GASTWD governors
      for (const auto& gastwddata : data.gastwd)
      {
        auto* gastwd = new Gastwd<ScalarT, IdxT>(gastwddata);
        addComponent(gastwd, gastwddata.label());
        gastwd->getPorts().connect(gastwddata, signal_nodes_);
      }

      // Add GASTWDAIR governors
      for (const auto& gastwdairdata : data.gastwdair)
      {
        auto* gastwdair = new Gastwdair<ScalarT, IdxT>(gastwdairdata);
        addComponent(gastwdair, gastwdairdata.label());
        gastwdair->getPorts().connect(gastwdairdata, signal_nodes_);
      }

      // Add GGOV1 governors
      for (const auto& ggov1data : data.ggov1)
      {
        auto* ggov1 = new Ggov1<ScalarT, IdxT>(ggov1data);
        addComponent(ggov1, ggov1data.label());
        ggov1->getPorts().connect(ggov1data, signal_nodes_);
      }

      // Add GGOV2 governors
      for (const auto& ggov2data : data.ggov2)
      {
        auto* ggov2 = new Ggov2<ScalarT, IdxT>(ggov2data);
        addComponent(ggov2, ggov2data.label());
        ggov2->getPorts().connect(ggov2data, signal_nodes_);
      }

      // Add GGOV3 governors
      for (const auto& ggov3data : data.ggov3)
      {
        auto* ggov3 = new Ggov3<ScalarT, IdxT>(ggov3data);
        addComponent(ggov3, ggov3data.label());
        ggov3->getPorts().connect(ggov3data, signal_nodes_);
      }

      // Add GPWSCC governors
      for (const auto& gpwsccdata : data.gpwscc)
      {
        auto* gpwscc = new Gpwscc<ScalarT, IdxT>(gpwsccdata);
        addComponent(gpwscc, gpwsccdata.label());
        gpwscc->getPorts().connect(gpwsccdata, signal_nodes_);
      }

      // Add H6B governors
      for (const auto& h6bdata : data.h6b)
      {
        auto* h6b = new H6b<ScalarT, IdxT>(h6bdata);
        addComponent(h6b, h6bdata.label());
        h6b->getPorts().connect(h6bdata, signal_nodes_);
      }

      // Add H6E governors
      for (const auto& h6edata : data.h6e)
      {
        auto* h6e = new H6e<ScalarT, IdxT>(h6edata);
        addComponent(h6e, h6edata.label());
        h6e->getPorts().connect(h6edata, signal_nodes_);
      }

      // Add HRSGSimple governors
      for (const auto& hrsgsimpledata : data.hrsgsimple)
      {
        auto* hrsgsimple = new Hrsgsimple<ScalarT, IdxT>(hrsgsimpledata);
        addComponent(hrsgsimple, hrsgsimpledata.label());
        hrsgsimple->getPorts().connect(hrsgsimpledata, signal_nodes_);
      }

      // Add HYG3 governors
      for (const auto& hyg3data : data.hyg3)
      {
        auto* hyg3 = new Hyg3<ScalarT, IdxT>(hyg3data);
        addComponent(hyg3, hyg3data.label());
        hyg3->getPorts().connect(hyg3data, signal_nodes_);
      }

      // Add HYGOV2 governors
      for (const auto& hygov2data : data.hygov2)
      {
        auto* hygov2 = new Hygov2<ScalarT, IdxT>(hygov2data);
        addComponent(hygov2, hygov2data.label());
        hygov2->getPorts().connect(hygov2data, signal_nodes_);
      }

      // Add HYGOV4 governors
      for (const auto& hygov4data : data.hygov4)
      {
        auto* hygov4 = new Hygov4<ScalarT, IdxT>(hygov4data);
        addComponent(hygov4, hygov4data.label());
        hygov4->getPorts().connect(hygov4data, signal_nodes_);
      }

      // Add HYGOVD governors
      for (const auto& hygovddata : data.hygovd)
      {
        auto* hygovd = new Hygovd<ScalarT, IdxT>(hygovddata);
        addComponent(hygovd, hygovddata.label());
        hygovd->getPorts().connect(hygovddata, signal_nodes_);
      }

      // Add HYGOVR governors
      for (const auto& hygovrdata : data.hygovr)
      {
        auto* hygovr = new Hygovr<ScalarT, IdxT>(hygovrdata);
        addComponent(hygovr, hygovrdata.label());
        hygovr->getPorts().connect(hygovrdata, signal_nodes_);
      }

      // Add IEEEG1 governors
      for (const auto& ieeeg1data : data.ieeeg1)
      {
        auto* ieeeg1 = new Ieeeg1<ScalarT, IdxT>(ieeeg1data);
        addComponent(ieeeg1, ieeeg1data.label());
        ieeeg1->getPorts().connect(ieeeg1data, signal_nodes_);
      }

      // Add IEEEG1PID governors
      for (const auto& ieeeg1piddata : data.ieeeg1pid)
      {
        auto* ieeeg1pid = new Ieeeg1pid<ScalarT, IdxT>(ieeeg1piddata);
        addComponent(ieeeg1pid, ieeeg1piddata.label());
        ieeeg1pid->getPorts().connect(ieeeg1piddata, signal_nodes_);
      }

      // Add IEEEG2 governors
      for (const auto& ieeeg2data : data.ieeeg2)
      {
        auto* ieeeg2 = new Ieeeg2<ScalarT, IdxT>(ieeeg2data);
        addComponent(ieeeg2, ieeeg2data.label());
        ieeeg2->getPorts().connect(ieeeg2data, signal_nodes_);
      }

      // Add IEEEG3 governors
      for (const auto& ieeeg3data : data.ieeeg3)
      {
        auto* ieeeg3 = new Ieeeg3<ScalarT, IdxT>(ieeeg3data);
        addComponent(ieeeg3, ieeeg3data.label());
        ieeeg3->getPorts().connect(ieeeg3data, signal_nodes_);
      }

      // Add IEEEG3GE governors
      for (const auto& ieeeg3gedata : data.ieeeg3ge)
      {
        auto* ieeeg3ge = new Ieeeg3ge<ScalarT, IdxT>(ieeeg3gedata);
        addComponent(ieeeg3ge, ieeeg3gedata.label());
        ieeeg3ge->getPorts().connect(ieeeg3gedata, signal_nodes_);
      }

      // Add IEESGO governors
      for (const auto& ieesgodata : data.ieesgo)
      {
        auto* ieesgo = new Ieesgo<ScalarT, IdxT>(ieesgodata);
        addComponent(ieesgo, ieesgodata.label());
        ieesgo->getPorts().connect(ieesgodata, signal_nodes_);
      }

      // Add IEESGOD governors
      for (const auto& ieesgoddata : data.ieesgod)
      {
        auto* ieesgod = new Ieesgod<ScalarT, IdxT>(ieesgoddata);
        addComponent(ieesgod, ieesgoddata.label());
        ieesgod->getPorts().connect(ieesgoddata, signal_nodes_);
      }

      // Add ISOGOV1 governors
      for (const auto& isogov1data : data.isogov1)
      {
        auto* isogov1 = new Isogov1<ScalarT, IdxT>(isogov1data);
        addComponent(isogov1, isogov1data.label());
        isogov1->getPorts().connect(isogov1data, signal_nodes_);
      }

      // Add PIDGOV governors
      for (const auto& pidgovdata : data.pidgov)
      {
        auto* pidgov = new Pidgov<ScalarT, IdxT>(pidgovdata);
        addComponent(pidgov, pidgovdata.label());
        pidgov->getPorts().connect(pidgovdata, signal_nodes_);
      }

      // Add TGOV1D governors
      for (const auto& tgov1ddata : data.tgov1d)
      {
        auto* tgov1d = new Tgov1d<ScalarT, IdxT>(tgov1ddata);
        addComponent(tgov1d, tgov1ddata.label());
        tgov1d->getPorts().connect(tgov1ddata, signal_nodes_);
      }

      // Add TGOV2 governors
      for (const auto& tgov2data : data.tgov2)
      {
        auto* tgov2 = new Tgov2<ScalarT, IdxT>(tgov2data);
        addComponent(tgov2, tgov2data.label());
        tgov2->getPorts().connect(tgov2data, signal_nodes_);
      }

      // Add TGOV3 governors
      for (const auto& tgov3data : data.tgov3)
      {
        auto* tgov3 = new Tgov3<ScalarT, IdxT>(tgov3data);
        addComponent(tgov3, tgov3data.label());
        tgov3->getPorts().connect(tgov3data, signal_nodes_);
      }

      // Add TGOV5 governors
      for (const auto& tgov5data : data.tgov5)
      {
        auto* tgov5 = new Tgov5<ScalarT, IdxT>(tgov5data);
        addComponent(tgov5, tgov5data.label());
        tgov5->getPorts().connect(tgov5data, signal_nodes_);
      }

      // Add TURCZT governors
      for (const auto& turcztdata : data.turczt)
      {
        auto* turczt = new Turczt<ScalarT, IdxT>(turcztdata);
        addComponent(turczt, turcztdata.label());
        turczt->getPorts().connect(turcztdata, signal_nodes_);
      }

      // Add UCBGT governors
      for (const auto& ucbgtdata : data.ucbgt)
      {
        auto* ucbgt = new Ucbgt<ScalarT, IdxT>(ucbgtdata);
        addComponent(ucbgt, ucbgtdata.label());
        ucbgt->getPorts().connect(ucbgtdata, signal_nodes_);
      }

      // Add UCCPSS governors
      for (const auto& uccpssdata : data.uccpss)
      {
        auto* uccpss = new Uccpss<ScalarT, IdxT>(uccpssdata);
        addComponent(uccpss, uccpssdata.label());
        uccpss->getPorts().connect(uccpssdata, signal_nodes_);
      }

      // Add UHRSG governors
      for (const auto& uhrsgdata : data.uhrsg)
      {
        auto* uhrsg = new Uhrsg<ScalarT, IdxT>(uhrsgdata);
        addComponent(uhrsg, uhrsgdata.label());
        uhrsg->getPorts().connect(uhrsgdata, signal_nodes_);
      }

      // Add URGS3T governors
      for (const auto& urgs3tdata : data.urgs3t)
      {
        auto* urgs3t = new Urgs3t<ScalarT, IdxT>(urgs3tdata);
        addComponent(urgs3t, urgs3tdata.label());
        urgs3t->getPorts().connect(urgs3tdata, signal_nodes_);
      }

      // Add W2301 governors
      for (const auto& w2301data : data.w2301)
      {
        auto* w2301 = new W2301<ScalarT, IdxT>(w2301data);
        addComponent(w2301, w2301data.label());
        w2301->getPorts().connect(w2301data, signal_nodes_);
      }

      // Add WEHGOV governors
      for (const auto& wehgovdata : data.wehgov)
      {
        auto* wehgov = new Wehgov<ScalarT, IdxT>(wehgovdata);
        addComponent(wehgov, wehgovdata.label());
        wehgov->getPorts().connect(wehgovdata, signal_nodes_);
      }

      // Add WESGOV governors
      for (const auto& wesgovdata : data.wesgov)
      {
        auto* wesgov = new Wesgov<ScalarT, IdxT>(wesgovdata);
        addComponent(wesgov, wesgovdata.label());
        wesgov->getPorts().connect(wesgovdata, signal_nodes_);
      }

      // Add WPIDHY governors
      for (const auto& wpidhydata : data.wpidhy)
      {
        auto* wpidhy = new Wpidhy<ScalarT, IdxT>(wpidhydata);
        addComponent(wpidhy, wpidhydata.label());
        wpidhy->getPorts().connect(wpidhydata, signal_nodes_);
      }

      // Add WSHYDD governors
      for (const auto& wshydddata : data.wshydd)
      {
        auto* wshydd = new Wshydd<ScalarT, IdxT>(wshydddata);
        addComponent(wshydd, wshydddata.label());
        wshydd->getPorts().connect(wshydddata, signal_nodes_);
      }

      // Add WSHYGP governors
      for (const auto& wshygpdata : data.wshygp)
      {
        auto* wshygp = new Wshygp<ScalarT, IdxT>(wshygpdata);
        addComponent(wshygp, wshygpdata.label());
        wshygp->getPorts().connect(wshygpdata, signal_nodes_);
      }

      // Add WSIEG1 governors
      for (const auto& wsieg1data : data.wsieg1)
      {
        auto* wsieg1 = new Wsieg1<ScalarT, IdxT>(wsieg1data);
        addComponent(wsieg1, wsieg1data.label());
        wsieg1->getPorts().connect(wsieg1data, signal_nodes_);
      }

      for (const auto& stabdata : data.stabilizer)
      {
        auto* stabilizer = new Ieeest<ScalarT, IdxT>(stabdata);
        addComponent(stabilizer, stabdata.label());
        stabilizer->getPorts().connect(stabdata, signal_nodes_);
      }

      // Add BASOEL2 limiters
      for (const auto& basoel2data : data.basoel2)
      {
        auto* basoel2 = new Basoel2<ScalarT, IdxT>(basoel2data);
        addComponent(basoel2, basoel2data.label());
        basoel2->getBusPorts().connect(basoel2data, lookup_bus);
        basoel2->getPorts().connect(basoel2data, signal_nodes_);
      }

      // Add BPASF stabilizers
      for (const auto& bpasfdata : data.bpasf)
      {
        auto* bpasf = new Bpasf<ScalarT, IdxT>(bpasfdata);
        addComponent(bpasf, bpasfdata.label());
        bpasf->getBusPorts().connect(bpasfdata, lookup_bus);
        bpasf->getPorts().connect(bpasfdata, signal_nodes_);
      }

      // Add IEE2ST stabilizers
      for (const auto& iee2stdata : data.iee2st)
      {
        auto* iee2st = new Iee2st<ScalarT, IdxT>(iee2stdata);
        addComponent(iee2st, iee2stdata.label());
        iee2st->getBusPorts().connect(iee2stdata, lookup_bus);
        iee2st->getPorts().connect(iee2stdata, signal_nodes_);
      }

      // Add IVOST stabilizers
      for (const auto& ivostdata : data.ivost)
      {
        auto* ivost = new Ivost<ScalarT, IdxT>(ivostdata);
        addComponent(ivost, ivostdata.label());
        ivost->getPorts().connect(ivostdata, signal_nodes_);
      }

      // Add MAXEX1 limiters
      for (const auto& maxex1data : data.maxex1)
      {
        auto* maxex1 = new Maxex1<ScalarT, IdxT>(maxex1data);
        addComponent(maxex1, maxex1data.label());
        maxex1->getPorts().connect(maxex1data, signal_nodes_);
      }

      // Add MAXEX2 limiters
      for (const auto& maxex2data : data.maxex2)
      {
        auto* maxex2 = new Maxex2<ScalarT, IdxT>(maxex2data);
        addComponent(maxex2, maxex2data.label());
        maxex2->getPorts().connect(maxex2data, signal_nodes_);
      }

      // Add MNLEX1 limiters
      for (const auto& mnlex1data : data.mnlex1)
      {
        auto* mnlex1 = new Mnlex1<ScalarT, IdxT>(mnlex1data);
        addComponent(mnlex1, mnlex1data.label());
        mnlex1->getBusPorts().connect(mnlex1data, lookup_bus);
        mnlex1->getPorts().connect(mnlex1data, signal_nodes_);
      }

      // Add MNLEX2 limiters
      for (const auto& mnlex2data : data.mnlex2)
      {
        auto* mnlex2 = new Mnlex2<ScalarT, IdxT>(mnlex2data);
        addComponent(mnlex2, mnlex2data.label());
        mnlex2->getBusPorts().connect(mnlex2data, lookup_bus);
        mnlex2->getPorts().connect(mnlex2data, signal_nodes_);
      }

      // Add MNLEX3 limiters
      for (const auto& mnlex3data : data.mnlex3)
      {
        auto* mnlex3 = new Mnlex3<ScalarT, IdxT>(mnlex3data);
        addComponent(mnlex3, mnlex3data.label());
        mnlex3->getBusPorts().connect(mnlex3data, lookup_bus);
        mnlex3->getPorts().connect(mnlex3data, signal_nodes_);
      }

      // Add OEL1 limiters
      for (const auto& oel1data : data.oel1)
      {
        auto* oel1 = new Oel1<ScalarT, IdxT>(oel1data);
        addComponent(oel1, oel1data.label());
        oel1->getPorts().connect(oel1data, signal_nodes_);
      }

      // Add OEL1B limiters
      for (const auto& oel1bdata : data.oel1b)
      {
        auto* oel1b = new Oel1b<ScalarT, IdxT>(oel1bdata);
        addComponent(oel1b, oel1bdata.label());
        oel1b->getPorts().connect(oel1bdata, signal_nodes_);
      }

      // Add OEL2C limiters
      for (const auto& oel2cdata : data.oel2c)
      {
        auto* oel2c = new Oel2c<ScalarT, IdxT>(oel2cdata);
        addComponent(oel2c, oel2cdata.label());
        oel2c->getPorts().connect(oel2cdata, signal_nodes_);
      }

      // Add OEL3C limiters
      for (const auto& oel3cdata : data.oel3c)
      {
        auto* oel3c = new Oel3c<ScalarT, IdxT>(oel3cdata);
        addComponent(oel3c, oel3cdata.label());
        oel3c->getPorts().connect(oel3cdata, signal_nodes_);
      }

      // Add OEL4C limiters
      for (const auto& oel4cdata : data.oel4c)
      {
        auto* oel4c = new Oel4c<ScalarT, IdxT>(oel4cdata);
        addComponent(oel4c, oel4cdata.label());
        oel4c->getBusPorts().connect(oel4cdata, lookup_bus);
        oel4c->getPorts().connect(oel4cdata, signal_nodes_);
      }

      // Add OEL5C limiters
      for (const auto& oel5cdata : data.oel5c)
      {
        auto* oel5c = new Oel5c<ScalarT, IdxT>(oel5cdata);
        addComponent(oel5c, oel5cdata.label());
        oel5c->getPorts().connect(oel5cdata, signal_nodes_);
      }

      // Add PFQRG stabilizers
      for (const auto& pfqrgdata : data.pfqrg)
      {
        auto* pfqrg = new Pfqrg<ScalarT, IdxT>(pfqrgdata);
        addComponent(pfqrg, pfqrgdata.label());
        pfqrg->getBusPorts().connect(pfqrgdata, lookup_bus);
        pfqrg->getPorts().connect(pfqrgdata, signal_nodes_);
      }

      // Add PSS1A stabilizers
      for (const auto& pss1adata : data.pss1a)
      {
        auto* pss1a = new Pss1a<ScalarT, IdxT>(pss1adata);
        addComponent(pss1a, pss1adata.label());
        pss1a->getBusPorts().connect(pss1adata, lookup_bus);
        pss1a->getPorts().connect(pss1adata, signal_nodes_);
      }

      // Add PSS2A stabilizers
      for (const auto& pss2adata : data.pss2a)
      {
        auto* pss2a = new Pss2a<ScalarT, IdxT>(pss2adata);
        addComponent(pss2a, pss2adata.label());
        pss2a->getPorts().connect(pss2adata, signal_nodes_);
      }

      // Add PSS2B stabilizers
      for (const auto& pss2bdata : data.pss2b)
      {
        auto* pss2b = new Pss2b<ScalarT, IdxT>(pss2bdata);
        addComponent(pss2b, pss2bdata.label());
        pss2b->getPorts().connect(pss2bdata, signal_nodes_);
      }

      // Add PSS2C stabilizers
      for (const auto& pss2cdata : data.pss2c)
      {
        auto* pss2c = new Pss2c<ScalarT, IdxT>(pss2cdata);
        addComponent(pss2c, pss2cdata.label());
        pss2c->getPorts().connect(pss2cdata, signal_nodes_);
      }

      // Add PSS3B stabilizers
      for (const auto& pss3bdata : data.pss3b)
      {
        auto* pss3b = new Pss3b<ScalarT, IdxT>(pss3bdata);
        addComponent(pss3b, pss3bdata.label());
        pss3b->getPorts().connect(pss3bdata, signal_nodes_);
      }

      // Add PSS3C stabilizers
      for (const auto& pss3cdata : data.pss3c)
      {
        auto* pss3c = new Pss3c<ScalarT, IdxT>(pss3cdata);
        addComponent(pss3c, pss3cdata.label());
        pss3c->getPorts().connect(pss3cdata, signal_nodes_);
      }

      // Add PSS4B stabilizers
      for (const auto& pss4bdata : data.pss4b)
      {
        auto* pss4b = new Pss4b<ScalarT, IdxT>(pss4bdata);
        addComponent(pss4b, pss4bdata.label());
        pss4b->getPorts().connect(pss4bdata, signal_nodes_);
      }

      // Add PSS4C stabilizers
      for (const auto& pss4cdata : data.pss4c)
      {
        auto* pss4c = new Pss4c<ScalarT, IdxT>(pss4cdata);
        addComponent(pss4c, pss4cdata.label());
        pss4c->getPorts().connect(pss4cdata, signal_nodes_);
      }

      // Add PSS5C stabilizers
      for (const auto& pss5cdata : data.pss5c)
      {
        auto* pss5c = new Pss5c<ScalarT, IdxT>(pss5cdata);
        addComponent(pss5c, pss5cdata.label());
        pss5c->getPorts().connect(pss5cdata, signal_nodes_);
      }

      // Add PSS6C stabilizers
      for (const auto& pss6cdata : data.pss6c)
      {
        auto* pss6c = new Pss6c<ScalarT, IdxT>(pss6cdata);
        addComponent(pss6c, pss6cdata.label());
        pss6c->getPorts().connect(pss6cdata, signal_nodes_);
      }

      // Add PSS7C stabilizers
      for (const auto& pss7cdata : data.pss7c)
      {
        auto* pss7c = new Pss7c<ScalarT, IdxT>(pss7cdata);
        addComponent(pss7c, pss7cdata.label());
        pss7c->getPorts().connect(pss7cdata, signal_nodes_);
      }

      // Add PSSSB stabilizers
      for (const auto& psssbdata : data.psssb)
      {
        auto* psssb = new Psssb<ScalarT, IdxT>(psssbdata);
        addComponent(psssb, psssbdata.label());
        psssb->getBusPorts().connect(psssbdata, lookup_bus);
        psssb->getPorts().connect(psssbdata, signal_nodes_);
      }

      // Add PSSSH stabilizers
      for (const auto& pssshdata : data.psssh)
      {
        auto* psssh = new Psssh<ScalarT, IdxT>(pssshdata);
        addComponent(psssh, pssshdata.label());
        psssh->getPorts().connect(pssshdata, signal_nodes_);
      }

      // Add PTIST1 stabilizers
      for (const auto& ptist1data : data.ptist1)
      {
        auto* ptist1 = new Ptist1<ScalarT, IdxT>(ptist1data);
        addComponent(ptist1, ptist1data.label());
        ptist1->getBusPorts().connect(ptist1data, lookup_bus);
        ptist1->getPorts().connect(ptist1data, signal_nodes_);
      }

      // Add PTIST3 stabilizers
      for (const auto& ptist3data : data.ptist3)
      {
        auto* ptist3 = new Ptist3<ScalarT, IdxT>(ptist3data);
        addComponent(ptist3, ptist3data.label());
        ptist3->getBusPorts().connect(ptist3data, lookup_bus);
        ptist3->getPorts().connect(ptist3data, signal_nodes_);
      }

      // Add SCL1C limiters
      for (const auto& scl1cdata : data.scl1c)
      {
        auto* scl1c = new Scl1c<ScalarT, IdxT>(scl1cdata);
        addComponent(scl1c, scl1cdata.label());
        scl1c->getBusPorts().connect(scl1cdata, lookup_bus);
        scl1c->getPorts().connect(scl1cdata, signal_nodes_);
      }

      // Add SCL2C limiters
      for (const auto& scl2cdata : data.scl2c)
      {
        auto* scl2c = new Scl2c<ScalarT, IdxT>(scl2cdata);
        addComponent(scl2c, scl2cdata.label());
        scl2c->getBusPorts().connect(scl2cdata, lookup_bus);
        scl2c->getPorts().connect(scl2cdata, signal_nodes_);
      }

      // Add ST2CUT stabilizers
      for (const auto& st2cutdata : data.st2cut)
      {
        auto* st2cut = new St2cut<ScalarT, IdxT>(st2cutdata);
        addComponent(st2cut, st2cutdata.label());
        st2cut->getBusPorts().connect(st2cutdata, lookup_bus);
        st2cut->getPorts().connect(st2cutdata, signal_nodes_);
      }

      // Add STAB1 stabilizers
      for (const auto& stab1data : data.stab1)
      {
        auto* stab1 = new Stab1<ScalarT, IdxT>(stab1data);
        addComponent(stab1, stab1data.label());
        stab1->getPorts().connect(stab1data, signal_nodes_);
      }

      // Add STAB2A stabilizers
      for (const auto& stab2adata : data.stab2a)
      {
        auto* stab2a = new Stab2a<ScalarT, IdxT>(stab2adata);
        addComponent(stab2a, stab2adata.label());
        stab2a->getPorts().connect(stab2adata, signal_nodes_);
      }

      // Add STAB3 stabilizers
      for (const auto& stab3data : data.stab3)
      {
        auto* stab3 = new Stab3<ScalarT, IdxT>(stab3data);
        addComponent(stab3, stab3data.label());
        stab3->getPorts().connect(stab3data, signal_nodes_);
      }

      // Add STAB4 stabilizers
      for (const auto& stab4data : data.stab4)
      {
        auto* stab4 = new Stab4<ScalarT, IdxT>(stab4data);
        addComponent(stab4, stab4data.label());
        stab4->getPorts().connect(stab4data, signal_nodes_);
      }

      // Add STBSVC stabilizers
      for (const auto& stbsvcdata : data.stbsvc)
      {
        auto* stbsvc = new Stbsvc<ScalarT, IdxT>(stbsvcdata);
        addComponent(stbsvc, stbsvcdata.label());
        stbsvc->getPorts().connect(stbsvcdata, signal_nodes_);
      }

      // Add UEL1 limiters
      for (const auto& uel1data : data.uel1)
      {
        auto* uel1 = new Uel1<ScalarT, IdxT>(uel1data);
        addComponent(uel1, uel1data.label());
        uel1->getBusPorts().connect(uel1data, lookup_bus);
        uel1->getPorts().connect(uel1data, signal_nodes_);
      }

      // Add UEL2 limiters
      for (const auto& uel2data : data.uel2)
      {
        auto* uel2 = new Uel2<ScalarT, IdxT>(uel2data);
        addComponent(uel2, uel2data.label());
        uel2->getBusPorts().connect(uel2data, lookup_bus);
        uel2->getPorts().connect(uel2data, signal_nodes_);
      }

      // Add UEL2C limiters
      for (const auto& uel2cdata : data.uel2c)
      {
        auto* uel2c = new Uel2c<ScalarT, IdxT>(uel2cdata);
        addComponent(uel2c, uel2cdata.label());
        uel2c->getBusPorts().connect(uel2cdata, lookup_bus);
        uel2c->getPorts().connect(uel2cdata, signal_nodes_);
      }

      // Add WSCCST stabilizers
      for (const auto& wsccstdata : data.wsccst)
      {
        auto* wsccst = new Wsccst<ScalarT, IdxT>(wsccstdata);
        addComponent(wsccst, wsccstdata.label());
        wsccst->getBusPorts().connect(wsccstdata, lookup_bus);
        wsccst->getPorts().connect(wsccstdata, signal_nodes_);
      }

      for (const auto& excitedata : data.exciter)
      {
        auto* exciter = new Ieeet1<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_nodes_);
      }

      for (const auto& excitedata : data.esdc1a)
      {
        auto* exciter = new Esdc1a<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_nodes_);
      }

      for (const auto& excitedata : data.sexspti)
      {
        auto* exciter = new SexsPti<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_nodes_);
      }

      // Add AC10C exciters
      for (const auto& ac10cdata : data.ac10c)
      {
        auto* ac10c = new Ac10c<ScalarT, IdxT>(ac10cdata);
        addComponent(ac10c, ac10cdata.label());
        ac10c->getBusPorts().connect(ac10cdata, lookup_bus);
        ac10c->getPorts().connect(ac10cdata, signal_nodes_);
      }

      // Add AC11C exciters
      for (const auto& ac11cdata : data.ac11c)
      {
        auto* ac11c = new Ac11c<ScalarT, IdxT>(ac11cdata);
        addComponent(ac11c, ac11cdata.label());
        ac11c->getBusPorts().connect(ac11cdata, lookup_bus);
        ac11c->getPorts().connect(ac11cdata, signal_nodes_);
      }

      // Add AC1C exciters
      for (const auto& ac1cdata : data.ac1c)
      {
        auto* ac1c = new Ac1c<ScalarT, IdxT>(ac1cdata);
        addComponent(ac1c, ac1cdata.label());
        ac1c->getBusPorts().connect(ac1cdata, lookup_bus);
        ac1c->getPorts().connect(ac1cdata, signal_nodes_);
      }

      // Add AC2C exciters
      for (const auto& ac2cdata : data.ac2c)
      {
        auto* ac2c = new Ac2c<ScalarT, IdxT>(ac2cdata);
        addComponent(ac2c, ac2cdata.label());
        ac2c->getBusPorts().connect(ac2cdata, lookup_bus);
        ac2c->getPorts().connect(ac2cdata, signal_nodes_);
      }

      // Add AC3C exciters
      for (const auto& ac3cdata : data.ac3c)
      {
        auto* ac3c = new Ac3c<ScalarT, IdxT>(ac3cdata);
        addComponent(ac3c, ac3cdata.label());
        ac3c->getBusPorts().connect(ac3cdata, lookup_bus);
        ac3c->getPorts().connect(ac3cdata, signal_nodes_);
      }

      // Add AC4C exciters
      for (const auto& ac4cdata : data.ac4c)
      {
        auto* ac4c = new Ac4c<ScalarT, IdxT>(ac4cdata);
        addComponent(ac4c, ac4cdata.label());
        ac4c->getBusPorts().connect(ac4cdata, lookup_bus);
        ac4c->getPorts().connect(ac4cdata, signal_nodes_);
      }

      // Add AC5C exciters
      for (const auto& ac5cdata : data.ac5c)
      {
        auto* ac5c = new Ac5c<ScalarT, IdxT>(ac5cdata);
        addComponent(ac5c, ac5cdata.label());
        ac5c->getBusPorts().connect(ac5cdata, lookup_bus);
        ac5c->getPorts().connect(ac5cdata, signal_nodes_);
      }

      // Add AC6C exciters
      for (const auto& ac6cdata : data.ac6c)
      {
        auto* ac6c = new Ac6c<ScalarT, IdxT>(ac6cdata);
        addComponent(ac6c, ac6cdata.label());
        ac6c->getBusPorts().connect(ac6cdata, lookup_bus);
        ac6c->getPorts().connect(ac6cdata, signal_nodes_);
      }

      // Add AC7C exciters
      for (const auto& ac7cdata : data.ac7c)
      {
        auto* ac7c = new Ac7c<ScalarT, IdxT>(ac7cdata);
        addComponent(ac7c, ac7cdata.label());
        ac7c->getBusPorts().connect(ac7cdata, lookup_bus);
        ac7c->getPorts().connect(ac7cdata, signal_nodes_);
      }

      // Add AC8B exciters
      for (const auto& ac8bdata : data.ac8b)
      {
        auto* ac8b = new Ac8b<ScalarT, IdxT>(ac8bdata);
        addComponent(ac8b, ac8bdata.label());
        ac8b->getBusPorts().connect(ac8bdata, lookup_bus);
        ac8b->getPorts().connect(ac8bdata, signal_nodes_);
      }

      // Add AC8C exciters
      for (const auto& ac8cdata : data.ac8c)
      {
        auto* ac8c = new Ac8c<ScalarT, IdxT>(ac8cdata);
        addComponent(ac8c, ac8cdata.label());
        ac8c->getBusPorts().connect(ac8cdata, lookup_bus);
        ac8c->getPorts().connect(ac8cdata, signal_nodes_);
      }

      // Add AC9C exciters
      for (const auto& ac9cdata : data.ac9c)
      {
        auto* ac9c = new Ac9c<ScalarT, IdxT>(ac9cdata);
        addComponent(ac9c, ac9cdata.label());
        ac9c->getBusPorts().connect(ac9cdata, lookup_bus);
        ac9c->getPorts().connect(ac9cdata, signal_nodes_);
      }

      // Add BBSEX1 exciters
      for (const auto& bbsex1data : data.bbsex1)
      {
        auto* bbsex1 = new Bbsex1<ScalarT, IdxT>(bbsex1data);
        addComponent(bbsex1, bbsex1data.label());
        bbsex1->getBusPorts().connect(bbsex1data, lookup_bus);
        bbsex1->getPorts().connect(bbsex1data, signal_nodes_);
      }

      // Add BPAEA exciters
      for (const auto& bpaeadata : data.bpaea)
      {
        auto* bpaea = new Bpaea<ScalarT, IdxT>(bpaeadata);
        addComponent(bpaea, bpaeadata.label());
        bpaea->getBusPorts().connect(bpaeadata, lookup_bus);
        bpaea->getPorts().connect(bpaeadata, signal_nodes_);
      }

      // Add BPAEB exciters
      for (const auto& bpaebdata : data.bpaeb)
      {
        auto* bpaeb = new Bpaeb<ScalarT, IdxT>(bpaebdata);
        addComponent(bpaeb, bpaebdata.label());
        bpaeb->getBusPorts().connect(bpaebdata, lookup_bus);
        bpaeb->getPorts().connect(bpaebdata, signal_nodes_);
      }

      // Add BPAEC exciters
      for (const auto& bpaecdata : data.bpaec)
      {
        auto* bpaec = new Bpaec<ScalarT, IdxT>(bpaecdata);
        addComponent(bpaec, bpaecdata.label());
        bpaec->getBusPorts().connect(bpaecdata, lookup_bus);
        bpaec->getPorts().connect(bpaecdata, signal_nodes_);
      }

      // Add BPAED exciters
      for (const auto& bpaeddata : data.bpaed)
      {
        auto* bpaed = new Bpaed<ScalarT, IdxT>(bpaeddata);
        addComponent(bpaed, bpaeddata.label());
        bpaed->getBusPorts().connect(bpaeddata, lookup_bus);
        bpaed->getPorts().connect(bpaeddata, signal_nodes_);
      }

      // Add BPAEF exciters
      for (const auto& bpaefdata : data.bpaef)
      {
        auto* bpaef = new Bpaef<ScalarT, IdxT>(bpaefdata);
        addComponent(bpaef, bpaefdata.label());
        bpaef->getBusPorts().connect(bpaefdata, lookup_bus);
        bpaef->getPorts().connect(bpaefdata, signal_nodes_);
      }

      // Add BPAEG exciters
      for (const auto& bpaegdata : data.bpaeg)
      {
        auto* bpaeg = new Bpaeg<ScalarT, IdxT>(bpaegdata);
        addComponent(bpaeg, bpaegdata.label());
        bpaeg->getBusPorts().connect(bpaegdata, lookup_bus);
        bpaeg->getPorts().connect(bpaegdata, signal_nodes_);
      }

      // Add BPAEJ exciters
      for (const auto& bpaejdata : data.bpaej)
      {
        auto* bpaej = new Bpaej<ScalarT, IdxT>(bpaejdata);
        addComponent(bpaej, bpaejdata.label());
        bpaej->getBusPorts().connect(bpaejdata, lookup_bus);
        bpaej->getPorts().connect(bpaejdata, signal_nodes_);
      }

      // Add BPAEK exciters
      for (const auto& bpaekdata : data.bpaek)
      {
        auto* bpaek = new Bpaek<ScalarT, IdxT>(bpaekdata);
        addComponent(bpaek, bpaekdata.label());
        bpaek->getBusPorts().connect(bpaekdata, lookup_bus);
        bpaek->getPorts().connect(bpaekdata, signal_nodes_);
      }

      // Add BPAFA exciters
      for (const auto& bpafadata : data.bpafa)
      {
        auto* bpafa = new Bpafa<ScalarT, IdxT>(bpafadata);
        addComponent(bpafa, bpafadata.label());
        bpafa->getBusPorts().connect(bpafadata, lookup_bus);
        bpafa->getPorts().connect(bpafadata, signal_nodes_);
      }

      // Add BPAFB exciters
      for (const auto& bpafbdata : data.bpafb)
      {
        auto* bpafb = new Bpafb<ScalarT, IdxT>(bpafbdata);
        addComponent(bpafb, bpafbdata.label());
        bpafb->getBusPorts().connect(bpafbdata, lookup_bus);
        bpafb->getPorts().connect(bpafbdata, signal_nodes_);
      }

      // Add BPAFC exciters
      for (const auto& bpafcdata : data.bpafc)
      {
        auto* bpafc = new Bpafc<ScalarT, IdxT>(bpafcdata);
        addComponent(bpafc, bpafcdata.label());
        bpafc->getBusPorts().connect(bpafcdata, lookup_bus);
        bpafc->getPorts().connect(bpafcdata, signal_nodes_);
      }

      // Add BPAFD exciters
      for (const auto& bpafddata : data.bpafd)
      {
        auto* bpafd = new Bpafd<ScalarT, IdxT>(bpafddata);
        addComponent(bpafd, bpafddata.label());
        bpafd->getBusPorts().connect(bpafddata, lookup_bus);
        bpafd->getPorts().connect(bpafddata, signal_nodes_);
      }

      // Add BPAFE exciters
      for (const auto& bpafedata : data.bpafe)
      {
        auto* bpafe = new Bpafe<ScalarT, IdxT>(bpafedata);
        addComponent(bpafe, bpafedata.label());
        bpafe->getBusPorts().connect(bpafedata, lookup_bus);
        bpafe->getPorts().connect(bpafedata, signal_nodes_);
      }

      // Add BPAFF exciters
      for (const auto& bpaffdata : data.bpaff)
      {
        auto* bpaff = new Bpaff<ScalarT, IdxT>(bpaffdata);
        addComponent(bpaff, bpaffdata.label());
        bpaff->getBusPorts().connect(bpaffdata, lookup_bus);
        bpaff->getPorts().connect(bpaffdata, signal_nodes_);
      }

      // Add BPAFG exciters
      for (const auto& bpafgdata : data.bpafg)
      {
        auto* bpafg = new Bpafg<ScalarT, IdxT>(bpafgdata);
        addComponent(bpafg, bpafgdata.label());
        bpafg->getBusPorts().connect(bpafgdata, lookup_bus);
        bpafg->getPorts().connect(bpafgdata, signal_nodes_);
      }

      // Add BPAFH exciters
      for (const auto& bpafhdata : data.bpafh)
      {
        auto* bpafh = new Bpafh<ScalarT, IdxT>(bpafhdata);
        addComponent(bpafh, bpafhdata.label());
        bpafh->getBusPorts().connect(bpafhdata, lookup_bus);
        bpafh->getPorts().connect(bpafhdata, signal_nodes_);
      }

      // Add BPAFJ exciters
      for (const auto& bpafjdata : data.bpafj)
      {
        auto* bpafj = new Bpafj<ScalarT, IdxT>(bpafjdata);
        addComponent(bpafj, bpafjdata.label());
        bpafj->getBusPorts().connect(bpafjdata, lookup_bus);
        bpafj->getPorts().connect(bpafjdata, signal_nodes_);
      }

      // Add BPAFK exciters
      for (const auto& bpafkdata : data.bpafk)
      {
        auto* bpafk = new Bpafk<ScalarT, IdxT>(bpafkdata);
        addComponent(bpafk, bpafkdata.label());
        bpafk->getBusPorts().connect(bpafkdata, lookup_bus);
        bpafk->getPorts().connect(bpafkdata, signal_nodes_);
      }

      // Add BPAFL exciters
      for (const auto& bpafldata : data.bpafl)
      {
        auto* bpafl = new Bpafl<ScalarT, IdxT>(bpafldata);
        addComponent(bpafl, bpafldata.label());
        bpafl->getBusPorts().connect(bpafldata, lookup_bus);
        bpafl->getPorts().connect(bpafldata, signal_nodes_);
      }

      // Add CELIN exciters
      for (const auto& celindata : data.celin)
      {
        auto* celin = new Celin<ScalarT, IdxT>(celindata);
        addComponent(celin, celindata.label());
        celin->getBusPorts().connect(celindata, lookup_bus);
        celin->getPorts().connect(celindata, signal_nodes_);
      }

      // Add DC1C exciters
      for (const auto& dc1cdata : data.dc1c)
      {
        auto* dc1c = new Dc1c<ScalarT, IdxT>(dc1cdata);
        addComponent(dc1c, dc1cdata.label());
        dc1c->getBusPorts().connect(dc1cdata, lookup_bus);
        dc1c->getPorts().connect(dc1cdata, signal_nodes_);
      }

      // Add DC2C exciters
      for (const auto& dc2cdata : data.dc2c)
      {
        auto* dc2c = new Dc2c<ScalarT, IdxT>(dc2cdata);
        addComponent(dc2c, dc2cdata.label());
        dc2c->getBusPorts().connect(dc2cdata, lookup_bus);
        dc2c->getPorts().connect(dc2cdata, signal_nodes_);
      }

      // Add DC4C exciters
      for (const auto& dc4cdata : data.dc4c)
      {
        auto* dc4c = new Dc4c<ScalarT, IdxT>(dc4cdata);
        addComponent(dc4c, dc4cdata.label());
        dc4c->getBusPorts().connect(dc4cdata, lookup_bus);
        dc4c->getPorts().connect(dc4cdata, signal_nodes_);
      }

      // Add EMAC1T exciters
      for (const auto& emac1tdata : data.emac1t)
      {
        auto* emac1t = new Emac1t<ScalarT, IdxT>(emac1tdata);
        addComponent(emac1t, emac1tdata.label());
        emac1t->getBusPorts().connect(emac1tdata, lookup_bus);
        emac1t->getPorts().connect(emac1tdata, signal_nodes_);
      }

      // Add ESAC1A exciters
      for (const auto& esac1adata : data.esac1a)
      {
        auto* esac1a = new Esac1a<ScalarT, IdxT>(esac1adata);
        addComponent(esac1a, esac1adata.label());
        esac1a->getBusPorts().connect(esac1adata, lookup_bus);
        esac1a->getPorts().connect(esac1adata, signal_nodes_);
      }

      // Add ESAC2A exciters
      for (const auto& esac2adata : data.esac2a)
      {
        auto* esac2a = new Esac2a<ScalarT, IdxT>(esac2adata);
        addComponent(esac2a, esac2adata.label());
        esac2a->getBusPorts().connect(esac2adata, lookup_bus);
        esac2a->getPorts().connect(esac2adata, signal_nodes_);
      }

      // Add ESAC3A exciters
      for (const auto& esac3adata : data.esac3a)
      {
        auto* esac3a = new Esac3a<ScalarT, IdxT>(esac3adata);
        addComponent(esac3a, esac3adata.label());
        esac3a->getBusPorts().connect(esac3adata, lookup_bus);
        esac3a->getPorts().connect(esac3adata, signal_nodes_);
      }

      // Add ESAC4A exciters
      for (const auto& esac4adata : data.esac4a)
      {
        auto* esac4a = new Esac4a<ScalarT, IdxT>(esac4adata);
        addComponent(esac4a, esac4adata.label());
        esac4a->getBusPorts().connect(esac4adata, lookup_bus);
        esac4a->getPorts().connect(esac4adata, signal_nodes_);
      }

      // Add ESAC5A exciters
      for (const auto& esac5adata : data.esac5a)
      {
        auto* esac5a = new Esac5a<ScalarT, IdxT>(esac5adata);
        addComponent(esac5a, esac5adata.label());
        esac5a->getBusPorts().connect(esac5adata, lookup_bus);
        esac5a->getPorts().connect(esac5adata, signal_nodes_);
      }

      // Add ESAC6A exciters
      for (const auto& esac6adata : data.esac6a)
      {
        auto* esac6a = new Esac6a<ScalarT, IdxT>(esac6adata);
        addComponent(esac6a, esac6adata.label());
        esac6a->getBusPorts().connect(esac6adata, lookup_bus);
        esac6a->getPorts().connect(esac6adata, signal_nodes_);
      }

      // Add ESAC7B exciters
      for (const auto& esac7bdata : data.esac7b)
      {
        auto* esac7b = new Esac7b<ScalarT, IdxT>(esac7bdata);
        addComponent(esac7b, esac7bdata.label());
        esac7b->getBusPorts().connect(esac7bdata, lookup_bus);
        esac7b->getPorts().connect(esac7bdata, signal_nodes_);
      }

      // Add ESAC8B exciters
      for (const auto& esac8bdata : data.esac8b)
      {
        auto* esac8b = new Esac8b<ScalarT, IdxT>(esac8bdata);
        addComponent(esac8b, esac8bdata.label());
        esac8b->getBusPorts().connect(esac8bdata, lookup_bus);
        esac8b->getPorts().connect(esac8bdata, signal_nodes_);
      }

      // Add ESAC8BGE exciters
      for (const auto& esac8bgedata : data.esac8bge)
      {
        auto* esac8bge = new Esac8bge<ScalarT, IdxT>(esac8bgedata);
        addComponent(esac8bge, esac8bgedata.label());
        esac8bge->getBusPorts().connect(esac8bgedata, lookup_bus);
        esac8bge->getPorts().connect(esac8bgedata, signal_nodes_);
      }

      // Add ESDC2A exciters
      for (const auto& esdc2adata : data.esdc2a)
      {
        auto* esdc2a = new Esdc2a<ScalarT, IdxT>(esdc2adata);
        addComponent(esdc2a, esdc2adata.label());
        esdc2a->getBusPorts().connect(esdc2adata, lookup_bus);
        esdc2a->getPorts().connect(esdc2adata, signal_nodes_);
      }

      // Add ESDC3A exciters
      for (const auto& esdc3adata : data.esdc3a)
      {
        auto* esdc3a = new Esdc3a<ScalarT, IdxT>(esdc3adata);
        addComponent(esdc3a, esdc3adata.label());
        esdc3a->getBusPorts().connect(esdc3adata, lookup_bus);
        esdc3a->getPorts().connect(esdc3adata, signal_nodes_);
      }

      // Add ESDC4B exciters
      for (const auto& esdc4bdata : data.esdc4b)
      {
        auto* esdc4b = new Esdc4b<ScalarT, IdxT>(esdc4bdata);
        addComponent(esdc4b, esdc4bdata.label());
        esdc4b->getBusPorts().connect(esdc4bdata, lookup_bus);
        esdc4b->getPorts().connect(esdc4bdata, signal_nodes_);
      }

      // Add ESST1A exciters
      for (const auto& esst1adata : data.esst1a)
      {
        auto* esst1a = new Esst1a<ScalarT, IdxT>(esst1adata);
        addComponent(esst1a, esst1adata.label());
        esst1a->getBusPorts().connect(esst1adata, lookup_bus);
        esst1a->getPorts().connect(esst1adata, signal_nodes_);
      }

      // Add ESST2A exciters
      for (const auto& esst2adata : data.esst2a)
      {
        auto* esst2a = new Esst2a<ScalarT, IdxT>(esst2adata);
        addComponent(esst2a, esst2adata.label());
        esst2a->getBusPorts().connect(esst2adata, lookup_bus);
        esst2a->getPorts().connect(esst2adata, signal_nodes_);
      }

      // Add ESST3A exciters
      for (const auto& esst3adata : data.esst3a)
      {
        auto* esst3a = new Esst3a<ScalarT, IdxT>(esst3adata);
        addComponent(esst3a, esst3adata.label());
        esst3a->getBusPorts().connect(esst3adata, lookup_bus);
        esst3a->getPorts().connect(esst3adata, signal_nodes_);
      }

      // Add ESST4B exciters
      for (const auto& esst4bdata : data.esst4b)
      {
        auto* esst4b = new Esst4b<ScalarT, IdxT>(esst4bdata);
        addComponent(esst4b, esst4bdata.label());
        esst4b->getBusPorts().connect(esst4bdata, lookup_bus);
        esst4b->getPorts().connect(esst4bdata, signal_nodes_);
      }

      // Add ESST5B exciters
      for (const auto& esst5bdata : data.esst5b)
      {
        auto* esst5b = new Esst5b<ScalarT, IdxT>(esst5bdata);
        addComponent(esst5b, esst5bdata.label());
        esst5b->getBusPorts().connect(esst5bdata, lookup_bus);
        esst5b->getPorts().connect(esst5bdata, signal_nodes_);
      }

      // Add ESST6B exciters
      for (const auto& esst6bdata : data.esst6b)
      {
        auto* esst6b = new Esst6b<ScalarT, IdxT>(esst6bdata);
        addComponent(esst6b, esst6bdata.label());
        esst6b->getBusPorts().connect(esst6bdata, lookup_bus);
        esst6b->getPorts().connect(esst6bdata, signal_nodes_);
      }

      // Add ESST7B exciters
      for (const auto& esst7bdata : data.esst7b)
      {
        auto* esst7b = new Esst7b<ScalarT, IdxT>(esst7bdata);
        addComponent(esst7b, esst7bdata.label());
        esst7b->getBusPorts().connect(esst7bdata, lookup_bus);
        esst7b->getPorts().connect(esst7bdata, signal_nodes_);
      }

      // Add ESURRY exciters
      for (const auto& esurrydata : data.esurry)
      {
        auto* esurry = new Esurry<ScalarT, IdxT>(esurrydata);
        addComponent(esurry, esurrydata.label());
        esurry->getBusPorts().connect(esurrydata, lookup_bus);
        esurry->getPorts().connect(esurrydata, signal_nodes_);
      }

      // Add EX2000 exciters
      for (const auto& ex2000data : data.ex2000)
      {
        auto* ex2000 = new Ex2000<ScalarT, IdxT>(ex2000data);
        addComponent(ex2000, ex2000data.label());
        ex2000->getBusPorts().connect(ex2000data, lookup_bus);
        ex2000->getPorts().connect(ex2000data, signal_nodes_);
      }

      // Add EXAC1 exciters
      for (const auto& exac1data : data.exac1)
      {
        auto* exac1 = new Exac1<ScalarT, IdxT>(exac1data);
        addComponent(exac1, exac1data.label());
        exac1->getBusPorts().connect(exac1data, lookup_bus);
        exac1->getPorts().connect(exac1data, signal_nodes_);
      }

      // Add EXAC1A exciters
      for (const auto& exac1adata : data.exac1a)
      {
        auto* exac1a = new Exac1a<ScalarT, IdxT>(exac1adata);
        addComponent(exac1a, exac1adata.label());
        exac1a->getBusPorts().connect(exac1adata, lookup_bus);
        exac1a->getPorts().connect(exac1adata, signal_nodes_);
      }

      // Add EXAC1M exciters
      for (const auto& exac1mdata : data.exac1m)
      {
        auto* exac1m = new Exac1m<ScalarT, IdxT>(exac1mdata);
        addComponent(exac1m, exac1mdata.label());
        exac1m->getBusPorts().connect(exac1mdata, lookup_bus);
        exac1m->getPorts().connect(exac1mdata, signal_nodes_);
      }

      // Add EXAC2 exciters
      for (const auto& exac2data : data.exac2)
      {
        auto* exac2 = new Exac2<ScalarT, IdxT>(exac2data);
        addComponent(exac2, exac2data.label());
        exac2->getBusPorts().connect(exac2data, lookup_bus);
        exac2->getPorts().connect(exac2data, signal_nodes_);
      }

      // Add EXAC3 exciters
      for (const auto& exac3data : data.exac3)
      {
        auto* exac3 = new Exac3<ScalarT, IdxT>(exac3data);
        addComponent(exac3, exac3data.label());
        exac3->getBusPorts().connect(exac3data, lookup_bus);
        exac3->getPorts().connect(exac3data, signal_nodes_);
      }

      // Add EXAC3A exciters
      for (const auto& exac3adata : data.exac3a)
      {
        auto* exac3a = new Exac3a<ScalarT, IdxT>(exac3adata);
        addComponent(exac3a, exac3adata.label());
        exac3a->getBusPorts().connect(exac3adata, lookup_bus);
        exac3a->getPorts().connect(exac3adata, signal_nodes_);
      }

      // Add EXAC4 exciters
      for (const auto& exac4data : data.exac4)
      {
        auto* exac4 = new Exac4<ScalarT, IdxT>(exac4data);
        addComponent(exac4, exac4data.label());
        exac4->getBusPorts().connect(exac4data, lookup_bus);
        exac4->getPorts().connect(exac4data, signal_nodes_);
      }

      // Add EXAC6A exciters
      for (const auto& exac6adata : data.exac6a)
      {
        auto* exac6a = new Exac6a<ScalarT, IdxT>(exac6adata);
        addComponent(exac6a, exac6adata.label());
        exac6a->getBusPorts().connect(exac6adata, lookup_bus);
        exac6a->getPorts().connect(exac6adata, signal_nodes_);
      }

      // Add EXAC8B exciters
      for (const auto& exac8bdata : data.exac8b)
      {
        auto* exac8b = new Exac8b<ScalarT, IdxT>(exac8bdata);
        addComponent(exac8b, exac8bdata.label());
        exac8b->getBusPorts().connect(exac8bdata, lookup_bus);
        exac8b->getPorts().connect(exac8bdata, signal_nodes_);
      }

      // Add EXBAS exciters
      for (const auto& exbasdata : data.exbas)
      {
        auto* exbas = new Exbas<ScalarT, IdxT>(exbasdata);
        addComponent(exbas, exbasdata.label());
        exbas->getBusPorts().connect(exbasdata, lookup_bus);
        exbas->getPorts().connect(exbasdata, signal_nodes_);
      }

      // Add EXBBC exciters
      for (const auto& exbbcdata : data.exbbc)
      {
        auto* exbbc = new Exbbc<ScalarT, IdxT>(exbbcdata);
        addComponent(exbbc, exbbcdata.label());
        exbbc->getBusPorts().connect(exbbcdata, lookup_bus);
        exbbc->getPorts().connect(exbbcdata, signal_nodes_);
      }

      // Add EXDC1 exciters
      for (const auto& exdc1data : data.exdc1)
      {
        auto* exdc1 = new Exdc1<ScalarT, IdxT>(exdc1data);
        addComponent(exdc1, exdc1data.label());
        exdc1->getBusPorts().connect(exdc1data, lookup_bus);
        exdc1->getPorts().connect(exdc1data, signal_nodes_);
      }

      // Add EXDC2A exciters
      for (const auto& exdc2adata : data.exdc2a)
      {
        auto* exdc2a = new Exdc2a<ScalarT, IdxT>(exdc2adata);
        addComponent(exdc2a, exdc2adata.label());
        exdc2a->getBusPorts().connect(exdc2adata, lookup_bus);
        exdc2a->getPorts().connect(exdc2adata, signal_nodes_);
      }

      // Add EXDC2GE exciters
      for (const auto& exdc2gedata : data.exdc2ge)
      {
        auto* exdc2ge = new Exdc2ge<ScalarT, IdxT>(exdc2gedata);
        addComponent(exdc2ge, exdc2gedata.label());
        exdc2ge->getBusPorts().connect(exdc2gedata, lookup_bus);
        exdc2ge->getPorts().connect(exdc2gedata, signal_nodes_);
      }

      // Add EXDC2PTI exciters
      for (const auto& exdc2ptidata : data.exdc2pti)
      {
        auto* exdc2pti = new Exdc2pti<ScalarT, IdxT>(exdc2ptidata);
        addComponent(exdc2pti, exdc2ptidata.label());
        exdc2pti->getBusPorts().connect(exdc2ptidata, lookup_bus);
        exdc2pti->getPorts().connect(exdc2ptidata, signal_nodes_);
      }

      // Add EXDC4 exciters
      for (const auto& exdc4data : data.exdc4)
      {
        auto* exdc4 = new Exdc4<ScalarT, IdxT>(exdc4data);
        addComponent(exdc4, exdc4data.label());
        exdc4->getBusPorts().connect(exdc4data, lookup_bus);
        exdc4->getPorts().connect(exdc4data, signal_nodes_);
      }

      // Add EXELI exciters
      for (const auto& exelidata : data.exeli)
      {
        auto* exeli = new Exeli<ScalarT, IdxT>(exelidata);
        addComponent(exeli, exelidata.label());
        exeli->getBusPorts().connect(exelidata, lookup_bus);
        exeli->getPorts().connect(exelidata, signal_nodes_);
      }

      // Add EXIVO exciters
      for (const auto& exivodata : data.exivo)
      {
        auto* exivo = new Exivo<ScalarT, IdxT>(exivodata);
        addComponent(exivo, exivodata.label());
        exivo->getBusPorts().connect(exivodata, lookup_bus);
        exivo->getPorts().connect(exivodata, signal_nodes_);
      }

      // Add EXPIC1 exciters
      for (const auto& expic1data : data.expic1)
      {
        auto* expic1 = new Expic1<ScalarT, IdxT>(expic1data);
        addComponent(expic1, expic1data.label());
        expic1->getBusPorts().connect(expic1data, lookup_bus);
        expic1->getPorts().connect(expic1data, signal_nodes_);
      }

      // Add EXST1GE exciters
      for (const auto& exst1gedata : data.exst1ge)
      {
        auto* exst1ge = new Exst1ge<ScalarT, IdxT>(exst1gedata);
        addComponent(exst1ge, exst1gedata.label());
        exst1ge->getBusPorts().connect(exst1gedata, lookup_bus);
        exst1ge->getPorts().connect(exst1gedata, signal_nodes_);
      }

      // Add EXST1PTI exciters
      for (const auto& exst1ptidata : data.exst1pti)
      {
        auto* exst1pti = new Exst1pti<ScalarT, IdxT>(exst1ptidata);
        addComponent(exst1pti, exst1ptidata.label());
        exst1pti->getBusPorts().connect(exst1ptidata, lookup_bus);
        exst1pti->getPorts().connect(exst1ptidata, signal_nodes_);
      }

      // Add EXST2 exciters
      for (const auto& exst2data : data.exst2)
      {
        auto* exst2 = new Exst2<ScalarT, IdxT>(exst2data);
        addComponent(exst2, exst2data.label());
        exst2->getBusPorts().connect(exst2data, lookup_bus);
        exst2->getPorts().connect(exst2data, signal_nodes_);
      }

      // Add EXST2A exciters
      for (const auto& exst2adata : data.exst2a)
      {
        auto* exst2a = new Exst2a<ScalarT, IdxT>(exst2adata);
        addComponent(exst2a, exst2adata.label());
        exst2a->getBusPorts().connect(exst2adata, lookup_bus);
        exst2a->getPorts().connect(exst2adata, signal_nodes_);
      }

      // Add EXST3 exciters
      for (const auto& exst3data : data.exst3)
      {
        auto* exst3 = new Exst3<ScalarT, IdxT>(exst3data);
        addComponent(exst3, exst3data.label());
        exst3->getBusPorts().connect(exst3data, lookup_bus);
        exst3->getPorts().connect(exst3data, signal_nodes_);
      }

      // Add EXST3A exciters
      for (const auto& exst3adata : data.exst3a)
      {
        auto* exst3a = new Exst3a<ScalarT, IdxT>(exst3adata);
        addComponent(exst3a, exst3adata.label());
        exst3a->getBusPorts().connect(exst3adata, lookup_bus);
        exst3a->getPorts().connect(exst3adata, signal_nodes_);
      }

      // Add EXST4B exciters
      for (const auto& exst4bdata : data.exst4b)
      {
        auto* exst4b = new Exst4b<ScalarT, IdxT>(exst4bdata);
        addComponent(exst4b, exst4bdata.label());
        exst4b->getBusPorts().connect(exst4bdata, lookup_bus);
        exst4b->getPorts().connect(exst4bdata, signal_nodes_);
      }

      // Add IEEET2 exciters
      for (const auto& ieeet2data : data.ieeet2)
      {
        auto* ieeet2 = new Ieeet2<ScalarT, IdxT>(ieeet2data);
        addComponent(ieeet2, ieeet2data.label());
        ieeet2->getBusPorts().connect(ieeet2data, lookup_bus);
        ieeet2->getPorts().connect(ieeet2data, signal_nodes_);
      }

      // Add IEEET3 exciters
      for (const auto& ieeet3data : data.ieeet3)
      {
        auto* ieeet3 = new Ieeet3<ScalarT, IdxT>(ieeet3data);
        addComponent(ieeet3, ieeet3data.label());
        ieeet3->getBusPorts().connect(ieeet3data, lookup_bus);
        ieeet3->getPorts().connect(ieeet3data, signal_nodes_);
      }

      // Add IEEET4 exciters
      for (const auto& ieeet4data : data.ieeet4)
      {
        auto* ieeet4 = new Ieeet4<ScalarT, IdxT>(ieeet4data);
        addComponent(ieeet4, ieeet4data.label());
        ieeet4->getBusPorts().connect(ieeet4data, lookup_bus);
        ieeet4->getPorts().connect(ieeet4data, signal_nodes_);
      }

      // Add IEEET5 exciters
      for (const auto& ieeet5data : data.ieeet5)
      {
        auto* ieeet5 = new Ieeet5<ScalarT, IdxT>(ieeet5data);
        addComponent(ieeet5, ieeet5data.label());
        ieeet5->getBusPorts().connect(ieeet5data, lookup_bus);
        ieeet5->getPorts().connect(ieeet5data, signal_nodes_);
      }

      // Add IEEEX1 exciters
      for (const auto& ieeex1data : data.ieeex1)
      {
        auto* ieeex1 = new Ieeex1<ScalarT, IdxT>(ieeex1data);
        addComponent(ieeex1, ieeex1data.label());
        ieeex1->getBusPorts().connect(ieeex1data, lookup_bus);
        ieeex1->getPorts().connect(ieeex1data, signal_nodes_);
      }

      // Add IEEEX2 exciters
      for (const auto& ieeex2data : data.ieeex2)
      {
        auto* ieeex2 = new Ieeex2<ScalarT, IdxT>(ieeex2data);
        addComponent(ieeex2, ieeex2data.label());
        ieeex2->getBusPorts().connect(ieeex2data, lookup_bus);
        ieeex2->getPorts().connect(ieeex2data, signal_nodes_);
      }

      // Add IEEEX3 exciters
      for (const auto& ieeex3data : data.ieeex3)
      {
        auto* ieeex3 = new Ieeex3<ScalarT, IdxT>(ieeex3data);
        addComponent(ieeex3, ieeex3data.label());
        ieeex3->getBusPorts().connect(ieeex3data, lookup_bus);
        ieeex3->getPorts().connect(ieeex3data, signal_nodes_);
      }

      // Add IEEEX4 exciters
      for (const auto& ieeex4data : data.ieeex4)
      {
        auto* ieeex4 = new Ieeex4<ScalarT, IdxT>(ieeex4data);
        addComponent(ieeex4, ieeex4data.label());
        ieeex4->getBusPorts().connect(ieeex4data, lookup_bus);
        ieeex4->getPorts().connect(ieeex4data, signal_nodes_);
      }

      // Add IEET1A exciters
      for (const auto& ieet1adata : data.ieet1a)
      {
        auto* ieet1a = new Ieet1a<ScalarT, IdxT>(ieet1adata);
        addComponent(ieet1a, ieet1adata.label());
        ieet1a->getBusPorts().connect(ieet1adata, lookup_bus);
        ieet1a->getPorts().connect(ieet1adata, signal_nodes_);
      }

      // Add IEET1B exciters
      for (const auto& ieet1bdata : data.ieet1b)
      {
        auto* ieet1b = new Ieet1b<ScalarT, IdxT>(ieet1bdata);
        addComponent(ieet1b, ieet1bdata.label());
        ieet1b->getBusPorts().connect(ieet1bdata, lookup_bus);
        ieet1b->getPorts().connect(ieet1bdata, signal_nodes_);
      }

      // Add IEET5A exciters
      for (const auto& ieet5adata : data.ieet5a)
      {
        auto* ieet5a = new Ieet5a<ScalarT, IdxT>(ieet5adata);
        addComponent(ieet5a, ieet5adata.label());
        ieet5a->getBusPorts().connect(ieet5adata, lookup_bus);
        ieet5a->getPorts().connect(ieet5adata, signal_nodes_);
      }

      // Add IEEX2A exciters
      for (const auto& ieex2adata : data.ieex2a)
      {
        auto* ieex2a = new Ieex2a<ScalarT, IdxT>(ieex2adata);
        addComponent(ieex2a, ieex2adata.label());
        ieex2a->getBusPorts().connect(ieex2adata, lookup_bus);
        ieex2a->getPorts().connect(ieex2adata, signal_nodes_);
      }

      // Add IVOEX exciters
      for (const auto& ivoexdata : data.ivoex)
      {
        auto* ivoex = new Ivoex<ScalarT, IdxT>(ivoexdata);
        addComponent(ivoex, ivoexdata.label());
        ivoex->getBusPorts().connect(ivoexdata, lookup_bus);
        ivoex->getPorts().connect(ivoexdata, signal_nodes_);
      }

      // Add MEXS exciters
      for (const auto& mexsdata : data.mexs)
      {
        auto* mexs = new Mexs<ScalarT, IdxT>(mexsdata);
        addComponent(mexs, mexsdata.label());
        mexs->getBusPorts().connect(mexsdata, lookup_bus);
        mexs->getPorts().connect(mexsdata, signal_nodes_);
      }

      // Add REXS exciters
      for (const auto& rexsdata : data.rexs)
      {
        auto* rexs = new Rexs<ScalarT, IdxT>(rexsdata);
        addComponent(rexs, rexsdata.label());
        rexs->getBusPorts().connect(rexsdata, lookup_bus);
        rexs->getPorts().connect(rexsdata, signal_nodes_);
      }

      // Add REXSY1 exciters
      for (const auto& rexsy1data : data.rexsy1)
      {
        auto* rexsy1 = new Rexsy1<ScalarT, IdxT>(rexsy1data);
        addComponent(rexsy1, rexsy1data.label());
        rexsy1->getBusPorts().connect(rexsy1data, lookup_bus);
        rexsy1->getPorts().connect(rexsy1data, signal_nodes_);
      }

      // Add REXSYS exciters
      for (const auto& rexsysdata : data.rexsys)
      {
        auto* rexsys = new Rexsys<ScalarT, IdxT>(rexsysdata);
        addComponent(rexsys, rexsysdata.label());
        rexsys->getBusPorts().connect(rexsysdata, lookup_bus);
        rexsys->getPorts().connect(rexsysdata, signal_nodes_);
      }

      // Add SCRX exciters
      for (const auto& scrxdata : data.scrx)
      {
        auto* scrx = new Scrx<ScalarT, IdxT>(scrxdata);
        addComponent(scrx, scrxdata.label());
        scrx->getBusPorts().connect(scrxdata, lookup_bus);
        scrx->getPorts().connect(scrxdata, signal_nodes_);
      }

      // Add SEXSGE exciters
      for (const auto& sexsgedata : data.sexsge)
      {
        auto* sexsge = new Sexsge<ScalarT, IdxT>(sexsgedata);
        addComponent(sexsge, sexsgedata.label());
        sexsge->getBusPorts().connect(sexsgedata, lookup_bus);
        sexsge->getPorts().connect(sexsgedata, signal_nodes_);
      }

      // Add ST10C exciters
      for (const auto& st10cdata : data.st10c)
      {
        auto* st10c = new St10c<ScalarT, IdxT>(st10cdata);
        addComponent(st10c, st10cdata.label());
        st10c->getBusPorts().connect(st10cdata, lookup_bus);
        st10c->getPorts().connect(st10cdata, signal_nodes_);
      }

      // Add ST1C exciters
      for (const auto& st1cdata : data.st1c)
      {
        auto* st1c = new St1c<ScalarT, IdxT>(st1cdata);
        addComponent(st1c, st1cdata.label());
        st1c->getBusPorts().connect(st1cdata, lookup_bus);
        st1c->getPorts().connect(st1cdata, signal_nodes_);
      }

      // Add ST2C exciters
      for (const auto& st2cdata : data.st2c)
      {
        auto* st2c = new St2c<ScalarT, IdxT>(st2cdata);
        addComponent(st2c, st2cdata.label());
        st2c->getBusPorts().connect(st2cdata, lookup_bus);
        st2c->getPorts().connect(st2cdata, signal_nodes_);
      }

      // Add ST3C exciters
      for (const auto& st3cdata : data.st3c)
      {
        auto* st3c = new St3c<ScalarT, IdxT>(st3cdata);
        addComponent(st3c, st3cdata.label());
        st3c->getBusPorts().connect(st3cdata, lookup_bus);
        st3c->getPorts().connect(st3cdata, signal_nodes_);
      }

      // Add ST4C exciters
      for (const auto& st4cdata : data.st4c)
      {
        auto* st4c = new St4c<ScalarT, IdxT>(st4cdata);
        addComponent(st4c, st4cdata.label());
        st4c->getBusPorts().connect(st4cdata, lookup_bus);
        st4c->getPorts().connect(st4cdata, signal_nodes_);
      }

      // Add ST5C exciters
      for (const auto& st5cdata : data.st5c)
      {
        auto* st5c = new St5c<ScalarT, IdxT>(st5cdata);
        addComponent(st5c, st5cdata.label());
        st5c->getBusPorts().connect(st5cdata, lookup_bus);
        st5c->getPorts().connect(st5cdata, signal_nodes_);
      }

      // Add ST6C exciters
      for (const auto& st6cdata : data.st6c)
      {
        auto* st6c = new St6c<ScalarT, IdxT>(st6cdata);
        addComponent(st6c, st6cdata.label());
        st6c->getBusPorts().connect(st6cdata, lookup_bus);
        st6c->getPorts().connect(st6cdata, signal_nodes_);
      }

      // Add ST6CPTI exciters
      for (const auto& st6cptidata : data.st6cpti)
      {
        auto* st6cpti = new St6cpti<ScalarT, IdxT>(st6cptidata);
        addComponent(st6cpti, st6cptidata.label());
        st6cpti->getBusPorts().connect(st6cptidata, lookup_bus);
        st6cpti->getPorts().connect(st6cptidata, signal_nodes_);
      }

      // Add ST7C exciters
      for (const auto& st7cdata : data.st7c)
      {
        auto* st7c = new St7c<ScalarT, IdxT>(st7cdata);
        addComponent(st7c, st7cdata.label());
        st7c->getBusPorts().connect(st7cdata, lookup_bus);
        st7c->getPorts().connect(st7cdata, signal_nodes_);
      }

      // Add ST8C exciters
      for (const auto& st8cdata : data.st8c)
      {
        auto* st8c = new St8c<ScalarT, IdxT>(st8cdata);
        addComponent(st8c, st8cdata.label());
        st8c->getBusPorts().connect(st8cdata, lookup_bus);
        st8c->getPorts().connect(st8cdata, signal_nodes_);
      }

      // Add ST9C exciters
      for (const auto& st9cdata : data.st9c)
      {
        auto* st9c = new St9c<ScalarT, IdxT>(st9cdata);
        addComponent(st9c, st9cdata.label());
        st9c->getBusPorts().connect(st9cdata, lookup_bus);
        st9c->getPorts().connect(st9cdata, signal_nodes_);
      }

      // Add TEXS exciters
      for (const auto& texsdata : data.texs)
      {
        auto* texs = new Texs<ScalarT, IdxT>(texsdata);
        addComponent(texs, texsdata.label());
        texs->getBusPorts().connect(texsdata, lookup_bus);
        texs->getPorts().connect(texsdata, signal_nodes_);
      }

      // Add URST5T exciters
      for (const auto& urst5tdata : data.urst5t)
      {
        auto* urst5t = new Urst5t<ScalarT, IdxT>(urst5tdata);
        addComponent(urst5t, urst5tdata.label());
        urst5t->getBusPorts().connect(urst5tdata, lookup_bus);
        urst5t->getPorts().connect(urst5tdata, signal_nodes_);
      }

      for (const auto& repcadata : data.repca)
      {
        auto* repca = new Repca<ScalarT, IdxT>(repcadata);
        addComponent(repca, repcadata.label());
        repca->getBusPorts().connect(repcadata, lookup_bus);

        repca->getPorts().connect(repcadata, signal_nodes_);
      }

      // Add WTGWGOA controllers
      for (const auto& wtgwgoadata : data.wtgwgoa)
      {
        auto* wtgwgoa = new Wtgwgoa<ScalarT, IdxT>(wtgwgoadata);
        addComponent(wtgwgoa, wtgwgoadata.label());
        wtgwgoa->getBusPorts().connect(wtgwgoadata, lookup_bus);
        wtgwgoa->getPorts().connect(wtgwgoadata, signal_nodes_);
      }

      // Add LCFB1 controllers
      for (const auto& lcfb1data : data.lcfb1)
      {
        auto* lcfb1 = new Lcfb1<ScalarT, IdxT>(lcfb1data);
        addComponent(lcfb1, lcfb1data.label());
        lcfb1->getPorts().connect(lcfb1data, signal_nodes_);
      }

      // Add LCFB1PTI controllers
      for (const auto& lcfb1ptidata : data.lcfb1pti)
      {
        auto* lcfb1pti = new Lcfb1pti<ScalarT, IdxT>(lcfb1ptidata);
        addComponent(lcfb1pti, lcfb1ptidata.label());
        lcfb1pti->getPorts().connect(lcfb1ptidata, signal_nodes_);
      }

      // Add PAUXSS1A controllers
      for (const auto& pauxss1adata : data.pauxss1a)
      {
        auto* pauxss1a = new Pauxss1a<ScalarT, IdxT>(pauxss1adata);
        addComponent(pauxss1a, pauxss1adata.label());
        pauxss1a->getPorts().connect(pauxss1adata, signal_nodes_);
      }

      // Add PF1 controllers
      for (const auto& pf1data : data.pf1)
      {
        auto* pf1 = new Pf1<ScalarT, IdxT>(pf1data);
        addComponent(pf1, pf1data.label());
        pf1->getBusPorts().connect(pf1data, lookup_bus);
        pf1->getPorts().connect(pf1data, signal_nodes_);
      }

      // Add PF2 controllers
      for (const auto& pf2data : data.pf2)
      {
        auto* pf2 = new Pf2<ScalarT, IdxT>(pf2data);
        addComponent(pf2, pf2data.label());
        pf2->getBusPorts().connect(pf2data, lookup_bus);
        pf2->getPorts().connect(pf2data, signal_nodes_);
      }

      // Add REPCB controllers
      for (const auto& repcbdata : data.repcb)
      {
        auto* repcb = new Repcb<ScalarT, IdxT>(repcbdata);
        addComponent(repcb, repcbdata.label());
        repcb->getBusPorts().connect(repcbdata, lookup_bus);
        repcb->getPorts().connect(repcbdata, signal_nodes_);
      }

      // Add REPCC controllers
      for (const auto& repccdata : data.repcc)
      {
        auto* repcc = new Repcc<ScalarT, IdxT>(repccdata);
        addComponent(repcc, repccdata.label());
        repcc->getBusPorts().connect(repccdata, lookup_bus);
        repcc->getPorts().connect(repccdata, signal_nodes_);
      }

      // Add REPCD controllers
      for (const auto& repcddata : data.repcd)
      {
        auto* repcd = new Repcd<ScalarT, IdxT>(repcddata);
        addComponent(repcd, repcddata.label());
        repcd->getBusPorts().connect(repcddata, lookup_bus);
        repcd->getPorts().connect(repcddata, signal_nodes_);
      }

      // Add REPCGFMC1 controllers
      for (const auto& repcgfmc1data : data.repcgfmc1)
      {
        auto* repcgfmc1 = new Repcgfmc1<ScalarT, IdxT>(repcgfmc1data);
        addComponent(repcgfmc1, repcgfmc1data.label());
        repcgfmc1->getBusPorts().connect(repcgfmc1data, lookup_bus);
        repcgfmc1->getPorts().connect(repcgfmc1data, signal_nodes_);
      }

      // Add VAR1 controllers
      for (const auto& var1data : data.var1)
      {
        auto* var1 = new Var1<ScalarT, IdxT>(var1data);
        addComponent(var1, var1data.label());
        var1->getBusPorts().connect(var1data, lookup_bus);
        var1->getPorts().connect(var1data, signal_nodes_);
      }

      // Add VAR2 controllers
      for (const auto& var2data : data.var2)
      {
        auto* var2 = new Var2<ScalarT, IdxT>(var2data);
        addComponent(var2, var2data.label());
        var2->getBusPorts().connect(var2data, lookup_bus);
        var2->getPorts().connect(var2data, signal_nodes_);
      }

      // Add constant signal sources
      for (const auto& srcdata : data.constant_source)
      {
        auto* source = new ConstantSignalSource<ScalarT, IdxT>(srcdata);
        addComponent(source, srcdata.label());
        source->getPorts().connect(srcdata, signal_nodes_);
      }

      // Add constant signal sources
      for (const auto& srcdata : data.function_source)
      {
        auto* source = new FunctionSignalSource<ScalarT, IdxT>(srcdata);
        addComponent(source, srcdata.label());
        source->getPorts().connect(srcdata, signal_nodes_);
      }

      // Add subsystems; they may use this system's buses and its external
      // buses. Added after devices, so devices above cannot use subsystem buses.
      if (!data.subsystems.empty())
      {
        std::vector<BusT*> visible_buses(external_buses);
        visible_buses.insert(visible_buses.end(), buses_.begin(), buses_.end());
        for (const auto& subsystem_data : data.subsystems)
        {
          auto subsystem = std::make_unique<SystemModel>(subsystem_data, visible_buses);
          addSubsystem(subsystem.get());
          subsystem.release();
        }
      }

      for (const auto& sink : data.monitor_sink)
      {
        monitor_->addSink(sink);
      }
    }

    /**
     * @brief Destructor for the system model
     *
     * If the SystemModel owns the components, it needs to delete them upon
     * destructor call.
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::~SystemModel()
    {
      if (owns_components_)
      {
        // Subsystem devices may hold this system's buses; delete them first.
        for (auto subsystem : subsystems_)
        {
          delete subsystem;
        }

        for (auto component : components_)
        {
          delete component;
        }

        for (auto bus : buses_)
        {
          delete bus;
        }
      }
    }

    /**
     * @brief Set component ID
     *
     * @note Should default to 0.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate system storage and bind buses and components to it.
     *
     * First sum the bus and component sizes, then allocate the system vectors
     * and bind each bus and component to its portion of those vectors.
     *
     * @pre Buses and components with nonzero size are unallocated or already
     * bound to external system storage.
     * @pre This system is not a subsystem.
     *
     * @throws std::runtime_error if storage allocation, child binding, model
     * verification, or initialization for sparse Jacobian discovery fails.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::allocate()
    {
      if (is_subsystem_)
      {
        Log::error() << "A subsystem is allocated by its top-level system\n";
        throw std::runtime_error("SystemModel allocation failed");
      }

      computeSize();

      // Allocate global vectors
      if (!allocated_)
      {
        // Topology changes invalidate the Jacobian sparsity pattern and COO-to-CSR map.
        delete csr_jac_;
        csr_jac_ = nullptr;

        delete[] map_to_csr_;
        map_to_csr_ = nullptr;

        nnz_ = 0;
        this->allocateVectors(size_);
      }

      if (y_.getSize() != size_
          || yp_.getSize() != size_
          || f_.getSize() != size_
          || abs_tol_.getSize() != size_)
      {
        Log::error() << "SystemModel vector sizes do not match the system size\n";
        throw std::runtime_error("SystemModel allocation failed");
      }

      bindChildren(0);

      // Verify component configuration
      if (!this->verifyAndLog())
      {
        throw std::runtime_error("SystemModel allocation failed");
      }

      // Signal input indices need all variable indices and a verified configuration
      if (this->setSignalIndices() != 0)
      {
        throw std::runtime_error("SystemModel allocation failed");
      }

      // Sparse-pattern discovery requires an initialized operating point. A failed
      // initialization aborts allocation before residual/Jacobian evaluation or
      // monitor startup.
      // @todo Replace with a sparsity analysis that sets the NNZ and allocates
      // the Jacobian without needing the Jacobian values.
      if (hasJacobian())
      {
        const int status = initialize();
        if (status != 0)
        {
          Log::error() << "System model initialization failed with status "
                       << status << '\n';
          throw std::runtime_error("SystemModel allocation failed");
        }
        evaluateResidual();
        evaluateJacobian();
      }

      initializeMonitor();
      startMonitor();

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Set and return the size of this system, including subsystems
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::computeSize()
    {
      size_ = 0;

      for (const auto& bus : buses_)
      {
        size_ += bus->size();
      }

      for (const auto& component : components_)
      {
        size_ += component->size();
      }

      for (const auto& subsystem : subsystems_)
      {
        size_ += subsystem->computeSize();
      }

      return size_;
    }

    /**
     * @brief Bind buses, components and subsystems to this system's vectors
     *
     * @param[in] global_offset - Global index of this system's first variable
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::bindChildren(IdxT global_offset)
    {
      offset_ = global_offset;

      // New indices invalidate a subsystem's Jacobian.
      if (is_subsystem_)
      {
        delete csr_jac_;
        csr_jac_ = nullptr;

        delete[] map_to_csr_;
        map_to_csr_ = nullptr;

        nnz_ = 0;
      }

      tag_.resize(size_);
      variable_indices_.resize(size_);
      residual_indices_.resize(size_);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, global_offset + j);
        this->setResidualIndex(j, global_offset + j);
      }

      IdxT offset = 0;

      for (const auto& bus : buses_)
      {
        const int bind_status = bus->bind(y_, yp_, f_, abs_tol_, offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind bus vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        if (bus->allocate() != 0)
        {
          Log::error() << "Failed to allocate bus data\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        for (IdxT j = 0; j < bus->size(); ++j)
        {
          bus->setVariableIndex(j, global_offset + offset + j);
          bus->setResidualIndex(j, global_offset + offset + j);
        }

        offset += bus->size();
      }

      for (const auto& component : components_)
      {
        const int bind_status = component->bind(y_, yp_, f_, abs_tol_, offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind component vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        if (component->allocate() != 0)
        {
          Log::error() << "Failed to allocate component data\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        for (IdxT j = 0; j < component->size(); ++j)
        {
          component->setVariableIndex(j, global_offset + offset + j);
          component->setResidualIndex(j, global_offset + offset + j);
        }

        offset += component->size();
      }

      for (const auto& subsystem : subsystems_)
      {
        const int bind_status = subsystem->bind(y_, yp_, f_, abs_tol_, offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind subsystem vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        subsystem->bindChildren(global_offset + offset);

        offset += subsystem->size();
      }

      if (offset != size_)
      {
        Log::error() << "Bound vector sizes do not match the system size\n";
        throw std::runtime_error("SystemModel allocation failed");
      }
    }

    /**
     * @brief Verify all components are configured correctly and IDs are unique
     *
     * Collects every problem reported by the components, each prefixed with
     * the component ID. passed() is true when all is well.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SystemModel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;

      // IDs are unique across a hierarchy, so only its top system checks them.
      if (!is_subsystem_)
      {
        checkUniqueIds(checks);
      }

      // Verify components
      for (const auto& component : components_)
      {
        const auto component_checks = component->verify();
        for (const auto& error : component_checks.errors())
        {
          checks.fail(std::format("component {}: {}", component->getGridKitComponentID(), error));
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        const auto subsystem_checks = subsystem->verify();
        for (const auto& error : subsystem_checks.errors())
        {
          checks.fail(std::format("subsystem {}: {}", subsystem->getGridKitComponentID(), error));
        }
      }

      return checks;
    }

    /**
     * @brief Set signal input indices of all components, including those
     * in subsystems.
     *
     * @pre All variable indices are assigned and the configuration is verified.
     *
     * Signal nodes belong to one system, so each signal source and its
     * inputs are in the same subsystem.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setSignalIndices()
    {
      int status = 0;

      for (const auto& component : components_)
      {
        if (component->setSignalIndices() != 0)
        {
          Log::error() << "Failed to set signal indices of component "
                       << component->getGridKitComponentID() << '\n';
          status = 1;
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        if (subsystem->setSignalIndices() != 0)
        {
          Log::error() << "Failed to set signal indices in subsystem "
                       << subsystem->getGridKitComponentID() << '\n';
          status = 1;
        }
      }

      return status;
    }

    /**
     * @brief Initialize buses first, then all the other components.
     *
     * @pre All buses and components must be allocated at this point.
     * @pre Bus variables are written before component variables in the
     * system variable vector.
     *
     * Each component initializes from its own initial values and the bus
     * voltages, so only the buses must come first.
     *
     * @todo Implement writing to system vectors in a thread-safe way.
     *
     * @note Currently assuming each component stores variables contiguously in memory and
     * that these are simply concatenated in the global system.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initialize()
    {
      int status = 0;

      for (const auto& bus : buses_)
      {
        status += bus->initialize();
      }

      for (const auto& component : components_)
      {
        status += component->initialize();
      }

      // Subsystem devices need the external buses initialized above.
      for (const auto& subsystem : subsystems_)
      {
        status += subsystem->initialize();
      }

      y_.setDataUpdated();
      yp_.setDataUpdated();

      // For DependencyTracking::Variable, set variable numbers at the top level
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        if (!is_subsystem_)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }
      }

      // allocate() initializes once before the system is allocated
      if (allocated_ && !is_subsystem_ && status == 0)
      {
        evaluateResidual();
        warnIfNotAtRest();
      }

      return status;
    }

    /**
     * @brief Warn about each bus and component that does not start at rest
     *
     * The state file gives the initial values. A missing, inconsistent, or
     * infeasible value leaves a residual at zero derivatives.
     *
     * @pre evaluateResidual() has been called after initialization.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::warnIfNotAtRest() const
    {
      const auto warn = [](const auto& model, const std::string& label)
      {
        const auto* residual = model.getResidual().getData();

        RealT largest{0};
        for (IdxT i = 0; i < model.getResidual().getSize() && std::isfinite(largest); ++i)
        {
          const RealT value = std::abs(static_cast<RealT>(residual[i]));
          if (!(value <= largest))
          {
            largest = value;
          }
        }

        if (!(largest <= REST_TOLERANCE))
        {
          Log::warning() << label << " does not start at rest, largest residual " << largest << '\n';
        }
      };

      for (const auto& bus : buses_)
      {
        warn(*bus, std::format("Bus {}", bus->busID()));
      }

      for (size_t i = 0; i < components_.size(); ++i)
      {
        warn(*components_[i], component_labels_[i]);
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->warnIfNotAtRest();
      }
    }

    /**
     * @brief Add monitors from buses and components and start monitor
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::initializeMonitor()
    {
      addMonitorsTo(*monitor_);
    }

    /**
     * @brief Add monitors from buses, components and subsystems to `monitor`
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addMonitorsTo(MonitorT& monitor) const
    {
      for (const auto* bus : buses_)
      {
        auto* mon = bus->getMonitor();
        if (mon && !mon->empty())
        {
          monitor.addMonitor(mon);
        }
      }

      for (const auto* component : components_)
      {
        auto* mon = component->getMonitor();
        if (mon && !mon->empty())
        {
          monitor.addMonitor(mon);
        }
      }

      for (const auto* subsystem : subsystems_)
      {
        subsystem->addMonitorsTo(monitor);
      }
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::startMonitor()
    {
      monitor_->start();
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::stopMonitor()
    {
      monitor_->stop();
    }

    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::monitoring() const
    {
      return !monitor_->empty();
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::printMonitoredVariables() const
    {
      monitor_->print();
    }

    /**
     * @todo Tagging differential variables
     *
     * Identify what variables in the system of differential-algebraic
     * equations are differential variables, i.e. their derivatives
     * appear in the equations.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::tagDifferentiable()
    {
      // Set initial values for global solution vectors; tag_ starts at offset_
      for (const auto& bus : buses_)
      {
        bus->tagDifferentiable();
        for (IdxT j = 0; j < bus->size(); ++j)
        {
          tag_[bus->getVariableIndex(j) - offset_] = bus->tag()[j];
        }
      }

      for (const auto& component : components_)
      {
        component->tagDifferentiable();
        for (IdxT j = 0; j < component->size(); ++j)
        {
          tag_[component->getVariableIndex(j) - offset_] = component->tag()[j];
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->tagDifferentiable();
        for (IdxT j = 0; j < subsystem->size(); ++j)
        {
          tag_[subsystem->getVariableIndex(j) - offset_] = subsystem->tag()[j];
        }
      }

      return 0;
    }

    /**
     * @brief Compute the absolute tolerance for each variable in the model
     *
     * @param rel_tol The relative tolerance which can be used to pick the
     *        absolute tolerance.
     * @return int 0 if successful, non-zero otherwise.
     *
     * This represents a "noise" level close to zero for which pure relative
     * error cannot be used.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      for (const auto& bus : buses_)
      {
        bus->setAbsoluteTolerance(rel_tol);
      }

      for (const auto& component : components_)
      {
        component->setAbsoluteTolerance(rel_tol);
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->setAbsoluteTolerance(rel_tol);
      }

      abs_tol_.setDataUpdated();

      return 0;
    }

    /**
     * @brief Compute system residual vector
     *
     * Buses and components read and write their bound system-vector slices
     * directly.
     *
     * @warning Residuals must be computed for buses, before component
     * residuals are computed. Buses own residuals for currents
     * Ir and Ii, but the contributions to these residuals come
     * from components. Buses assign their residual values, while components
     * add to those values by in-place addition. This is why (for now) bus
     * residuals need to be computed first.
     * For the same reason, external buses are evaluated before subsystems.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateResidual()
    {
      for (const auto& bus : buses_)
      {
        bus->evaluateResidual();
      }

      for (const auto& component : components_)
      {
        component->evaluateResidual();
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->evaluateResidual();
      }

      f_.setDataUpdated();

      return 0;
    }

    /**
     * @brief Update time
     *
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::updateTime(RealT t, RealT a)
    {
      time_  = t;
      alpha_ = a;
      for (const auto& component : components_)
      {
        component->updateTime(t, a);
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->updateTime(t, a);
      }
    }

    /**
     * @brief Add bus
     *
     * Add bus at the end of the bus array and map bus ID with GridKit's ID for the bus
     *
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addBus(BusT* bus)
    {
      IdxT gridkit_bus_id                = static_cast<IdxT>(buses_.size());
      gridkit_bus_indices_[bus->busID()] = gridkit_bus_id;
      buses_.push_back(bus);
      allocated_ = false;
    }

    /**
     * @brief Add component
     *
     * Add component at the end of the components array and set GridKit's component ID
     *
     * @param[in] component - Component to add
     * @param[in] label     - ComponentData::label() of the device (e.g. "Genrou_1"),
     *                        or empty for components without case-file data
     *
     * @pre This system has no subsystems.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addComponent(ComponentT* component, const std::string& label)
    {
      if (!subsystems_.empty())
      {
        Log::error() << "A system with subsystems cannot contain devices\n";
        throw std::runtime_error("SystemModel::addComponent failed");
      }

      IdxT gridkit_component_id = static_cast<IdxT>(components_.size());
      component->setGridKitComponentID(gridkit_component_id);
      component->setSystemBase(this->freq_system_base_,
                               this->va_system_base_);
      components_.push_back(component);
      component_labels_.push_back(label);
      if (!label.empty())
      {
        gridkit_component_indices_[label] = gridkit_component_id;
      }
      allocated_ = false;
    }

    /**
     * @brief Add subsystem; deleted with this system if it owns its components
     *
     * @pre The subsystem is not allocated and not part of another system, and
     * has the same system bases. This system has no devices.
     *
     * @note Repeated IDs are reported by verify().
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addSubsystem(SystemModel* subsystem)
    {
      if (subsystem == nullptr || subsystem == this || subsystem->is_subsystem_)
      {
        Log::error() << "Invalid subsystem or subsystem already in a system\n";
        throw std::runtime_error("SystemModel::addSubsystem failed");
      }

      if (!components_.empty())
      {
        Log::error() << "A system with devices cannot contain subsystems\n";
        throw std::runtime_error("SystemModel::addSubsystem failed");
      }

      if (subsystem->freq_system_base_ != this->freq_system_base_
          || subsystem->va_system_base_ != this->va_system_base_)
      {
        Log::error() << "Subsystem bases differ from the parent's\n";
        throw std::runtime_error("SystemModel::addSubsystem failed");
      }

      subsystem->is_subsystem_ = true;
      subsystem->setGridKitComponentID(static_cast<IdxT>(subsystems_.size()));
      subsystems_.push_back(subsystem);
      allocated_ = false;
    }

    /**
     * @brief Report every bus, signal, component or subsystem ID that repeats
     * in this system's tree
     *
     * One tree insert per ID, so the cost is N log N in the number of IDs.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::checkUniqueIds(Model::ConfigurationChecks& checks) const
    {
      std::set<IdxT>        bus_ids;
      std::set<IdxT>        signal_ids;
      std::set<std::string> labels;
      std::set<std::string> subsystem_ids;

      std::vector<const SystemModel*> systems{this};
      for (std::size_t entry = 0; entry < systems.size(); ++entry)
      {
        const SystemModel* system = systems[entry];

        if (!system->id_.empty() && !subsystem_ids.insert(system->id_).second)
        {
          checks.fail(std::format("Duplicate subsystem ID {}", system->id_));
        }

        // TODO: buses built in code share INVALID_INDEX, so they are not checked.
        for (const auto* bus : system->buses_)
        {
          if (bus->busID() != INVALID_INDEX<IdxT> && !bus_ids.insert(bus->busID()).second)
          {
            checks.fail(std::format("Duplicate bus ID {}", bus->busID()));
          }
        }

        for (const auto* node : system->signal_nodes_.nodes())
        {
          if (!signal_ids.insert(node->signalId()).second)
          {
            checks.fail(std::format("Duplicate signal ID {}", node->signalId()));
          }
        }

        for (const auto& label : system->component_labels_)
        {
          if (!label.empty() && !labels.insert(label).second)
          {
            checks.fail(std::format("Duplicate component {}", label));
          }
        }

        systems.insert(systems.end(), system->subsystems_.begin(), system->subsystems_.end());
      }
    }

    /**
     * @brief Set system bases and propagate them to existing components.
     *
     * @param[in] freq_system_base - System frequency base in Hz.
     * @param[in] va_system_base - System power base in VA.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSystemBase(
        RealT freq_system_base, RealT va_system_base)
    {
      ComponentT::setSystemBase(freq_system_base, va_system_base);

      for (auto* component : components_)
      {
        component->setSystemBase(freq_system_base, va_system_base);
      }

      for (auto* subsystem : subsystems_)
      {
        subsystem->setSystemBase(freq_system_base, va_system_base);
      }
    }

    /**
     * @brief Return pointer to a bus of this system, its subsystems, or an
     * external bus
     *
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::BusT*
    SystemModel<scalar_type, index_type>::getBus(IdxT bus_id)
    {
      BusT* bus = findBus(bus_id);
      if (bus == nullptr && external_buses_.contains(bus_id))
      {
        bus = external_buses_.at(bus_id);
      }
      if (bus == nullptr)
      {
        Log::error() << "Unknown bus " << bus_id << "\n";
        throw std::runtime_error("SystemModel bus lookup failed");
      }
      return bus;
    }

    /**
     * @brief Return pointer to a bus of this system or its subsystems, or
     * nullptr if there is none
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::BusT*
    SystemModel<scalar_type, index_type>::findBus(IdxT bus_id)
    {
      BusT*      bus = nullptr;
      const auto it  = gridkit_bus_indices_.find(bus_id);
      if (it != gridkit_bus_indices_.end())
      {
        bus = buses_[it->second];
        assert(bus->busID() == bus_id);
      }

      for (IdxT subsystem = 0; bus == nullptr && subsystem < numSubsystems(); ++subsystem)
      {
        bus = subsystems_[subsystem]->findBus(bus_id);
      }
      return bus;
    }

    /**
     * @brief Return the number of this system's own buses, without those of
     * its subsystems
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::numBuses() const
    {
      return static_cast<IdxT>(buses_.size());
    }

    /**
     * @brief Return the bus_id of one of this system's own buses
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::getBusId(IdxT gridkit_bus_id) const
    {
      return buses_.at(gridkit_bus_id)->busID();
    }

    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::numComponents() const
    {
      return static_cast<IdxT>(components_.size());
    }

    /**
     * @brief Return the label (device class and case-file ID) of a component of
     * this system, empty if it has none
     */
    template <typename scalar_type, typename index_type>
    const std::string&
    SystemModel<scalar_type, index_type>::getComponentLabel(IdxT gridkit_component_id) const
    {
      return component_labels_.at(gridkit_component_id);
    }

    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::numSubsystems() const
    {
      return static_cast<IdxT>(subsystems_.size());
    }

    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>*
    SystemModel<scalar_type, index_type>::getSubsystem(IdxT index)
    {
      return subsystems_.at(index);
    }

    /**
     * @brief Global index of this system's first variable and residual
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT
    SystemModel<scalar_type, index_type>::offset() const
    {
      return offset_;
    }

    /**
     * @brief External buses of this subsystem, in construction order
     */
    template <typename scalar_type, typename index_type>
    const std::vector<typename SystemModel<scalar_type, index_type>::BusT*>&
    SystemModel<scalar_type, index_type>::getExternalBuses() const
    {
      return ordered_external_buses_;
    }

    /**
     * @brief Return pointer to a signal of this system or its subsystems
     *
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SignalNodeT*
    SystemModel<scalar_type, index_type>::getSignalNode(IdxT signal_id)
    {
      SignalNodeT* node = findSignalNode(signal_id);
      if (node == nullptr)
      {
        Log::error() << "Unknown signal " << signal_id << "\n";
        throw std::runtime_error("SystemModel signal lookup failed");
      }
      return node;
    }

    /**
     * @brief Return pointer to a signal of this system or its subsystems, or
     * nullptr if there is none
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SignalNodeT*
    SystemModel<scalar_type, index_type>::findSignalNode(IdxT signal_id)
    {
      SignalNodeT* node = signal_nodes_.find(signal_id);
      for (IdxT subsystem = 0; node == nullptr && subsystem < numSubsystems(); ++subsystem)
      {
        node = subsystems_[subsystem]->findSignalNode(signal_id);
      }
      return node;
    }

    /**
     * @brief Return pointer to a component
     *
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::ComponentT*
    SystemModel<scalar_type, index_type>::getComponent(IdxT gridkit_component_id)
    {
      // gridkit_component_id_ is set by System model and guaranteed to be unique
      return components_[gridkit_component_id];
    }

    /**
     * @brief Return pointer to a branch of this system or its subsystems by
     * case-file `id`
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::BranchT*
    SystemModel<scalar_type, index_type>::getBranch(const std::string& id)
    {
      BranchT* branch = dynamic_cast<BranchT*>(findComponent("Branch_" + id));
      if (branch == nullptr)
      {
        Log::error() << "Unknown branch " << id << "\n";
        throw std::runtime_error("SystemModel branch lookup failed");
      }
      return branch;
    }

    /**
     * @brief Return pointer to a component of this system or its subsystems by
     * label (device class and case-file ID, e.g. "Genrou_1")
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::ComponentT*
    SystemModel<scalar_type, index_type>::getComponent(const std::string& label)
    {
      ComponentT* component = findComponent(label);
      if (component == nullptr)
      {
        Log::error() << "Unknown component " << label << "\n";
        throw std::runtime_error("SystemModel component lookup failed");
      }
      return component;
    }

    /**
     * @brief Return pointer to a component of this system or its subsystems by
     * label, or nullptr if there is none
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::ComponentT*
    SystemModel<scalar_type, index_type>::findComponent(const std::string& label)
    {
      ComponentT* component = nullptr;
      const auto  it        = gridkit_component_indices_.find(label);
      if (it != gridkit_component_indices_.end())
      {
        component = components_[it->second];
      }

      for (IdxT subsystem = 0; component == nullptr && subsystem < numSubsystems(); ++subsystem)
      {
        component = subsystems_[subsystem]->findComponent(label);
      }
      return component;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
