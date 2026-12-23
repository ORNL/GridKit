#include <algorithm>
#include <cassert>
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

      // Add signal connectors
      for (const auto& signaldata : data.signal)
      {
        signal_connectors_.add(signaldata);
      }

      // Add electrical buses
      for (const auto& busdata : data.bus)
      {
        BusBase<ScalarT, IdxT>* bus = BusFactory<ScalarT, IdxT>::create(busdata, signal_connectors_);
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

        regca->getPorts().connect(regcadata, signal_connectors_);
      }

      // Add CBEST converters
      for (const auto& cbestdata : data.cbest)
      {
        auto* cbest = new Cbest<ScalarT, IdxT>(cbestdata);
        addComponent(cbest, cbestdata.label());
        cbest->getBusPorts().connect(cbestdata, lookup_bus);
        cbest->getPorts().connect(cbestdata, signal_connectors_);
      }

      // Add CIMTR3 converters
      for (const auto& cimtr3data : data.cimtr3)
      {
        auto* cimtr3 = new Cimtr3<ScalarT, IdxT>(cimtr3data);
        addComponent(cimtr3, cimtr3data.label());
        cimtr3->getBusPorts().connect(cimtr3data, lookup_bus);
        cimtr3->getPorts().connect(cimtr3data, signal_connectors_);
      }

      // Add CSTATT converters
      for (const auto& cstattdata : data.cstatt)
      {
        auto* cstatt = new Cstatt<ScalarT, IdxT>(cstattdata);
        addComponent(cstatt, cstattdata.label());
        cstatt->getBusPorts().connect(cstattdata, lookup_bus);
        cstatt->getPorts().connect(cstattdata, signal_connectors_);
      }

      // Add CSVGN1 converters
      for (const auto& csvgn1data : data.csvgn1)
      {
        auto* csvgn1 = new Csvgn1<ScalarT, IdxT>(csvgn1data);
        addComponent(csvgn1, csvgn1data.label());
        csvgn1->getBusPorts().connect(csvgn1data, lookup_bus);
        csvgn1->getPorts().connect(csvgn1data, signal_connectors_);
      }

      // Add PV1G converters
      for (const auto& pv1gdata : data.pv1g)
      {
        auto* pv1g = new Pv1g<ScalarT, IdxT>(pv1gdata);
        addComponent(pv1g, pv1gdata.label());
        pv1g->getBusPorts().connect(pv1gdata, lookup_bus);
        pv1g->getPorts().connect(pv1gdata, signal_connectors_);
      }

      // Add PVD1 converters
      for (const auto& pvd1data : data.pvd1)
      {
        auto* pvd1 = new Pvd1<ScalarT, IdxT>(pvd1data);
        addComponent(pvd1, pvd1data.label());
        pvd1->getBusPorts().connect(pvd1data, lookup_bus);
        pvd1->getPorts().connect(pvd1data, signal_connectors_);
      }

      // Add REGCC converters
      for (const auto& regccdata : data.regcc)
      {
        auto* regcc = new Regcc<ScalarT, IdxT>(regccdata);
        addComponent(regcc, regccdata.label());
        regcc->getBusPorts().connect(regccdata, lookup_bus);
        regcc->getPorts().connect(regccdata, signal_connectors_);
      }

      // Add REGFMA1 converters
      for (const auto& regfma1data : data.regfma1)
      {
        auto* regfma1 = new Regfma1<ScalarT, IdxT>(regfma1data);
        addComponent(regfma1, regfma1data.label());
        regfma1->getBusPorts().connect(regfma1data, lookup_bus);
        regfma1->getPorts().connect(regfma1data, signal_connectors_);
      }

      // Add REGFMB1 converters
      for (const auto& regfmb1data : data.regfmb1)
      {
        auto* regfmb1 = new Regfmb1<ScalarT, IdxT>(regfmb1data);
        addComponent(regfmb1, regfmb1data.label());
        regfmb1->getBusPorts().connect(regfmb1data, lookup_bus);
        regfmb1->getPorts().connect(regfmb1data, signal_connectors_);
      }

      // Add SVCWSC converters
      for (const auto& svcwscdata : data.svcwsc)
      {
        auto* svcwsc = new Svcwsc<ScalarT, IdxT>(svcwscdata);
        addComponent(svcwsc, svcwscdata.label());
        svcwsc->getBusPorts().connect(svcwscdata, lookup_bus);
        svcwsc->getPorts().connect(svcwscdata, signal_connectors_);
      }

      // Add WT2G1 converters
      for (const auto& wt2g1data : data.wt2g1)
      {
        auto* wt2g1 = new Wt2g1<ScalarT, IdxT>(wt2g1data);
        addComponent(wt2g1, wt2g1data.label());
        wt2g1->getBusPorts().connect(wt2g1data, lookup_bus);
        wt2g1->getPorts().connect(wt2g1data, signal_connectors_);
      }

      // Add WT3G1 converters
      for (const auto& wt3g1data : data.wt3g1)
      {
        auto* wt3g1 = new Wt3g1<ScalarT, IdxT>(wt3g1data);
        addComponent(wt3g1, wt3g1data.label());
        wt3g1->getBusPorts().connect(wt3g1data, lookup_bus);
        wt3g1->getPorts().connect(wt3g1data, signal_connectors_);
      }

      // Add WT4G1 converters
      for (const auto& wt4g1data : data.wt4g1)
      {
        auto* wt4g1 = new Wt4g1<ScalarT, IdxT>(wt4g1data);
        addComponent(wt4g1, wt4g1data.label());
        wt4g1->getBusPorts().connect(wt4g1data, lookup_bus);
        wt4g1->getPorts().connect(wt4g1data, signal_connectors_);
      }

      // Add branches
      for (const auto& branchdata : data.branch)
      {
        auto* branch = new BranchT(branchdata);
        addComponent(branch, branchdata.label());
        branch->getBusPorts().connect(branchdata, lookup_bus);
        branch->getPorts().connect(branchdata, signal_connectors_);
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

      // Add CIM5 loads
      for (const auto& cim5data : data.cim5)
      {
        auto* cim5 = new Cim5<ScalarT, IdxT>(cim5data);
        addComponent(cim5, cim5data.label());
        cim5->getBusPorts().connect(cim5data, lookup_bus);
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
        ieel->getPorts().connect(ieeldata, signal_connectors_);
      }

      // Add LDFR loads
      for (const auto& ldfrdata : data.ldfr)
      {
        auto* ldfr = new Ldfr<ScalarT, IdxT>(ldfrdata);
        addComponent(ldfr, ldfrdata.label());
        ldfr->getBusPorts().connect(ldfrdata, lookup_bus);
        ldfr->getPorts().connect(ldfrdata, signal_connectors_);
      }

      // Add WSCC loads
      for (const auto& wsccdata : data.wscc)
      {
        auto* wscc = new Wscc<ScalarT, IdxT>(wsccdata);
        addComponent(wscc, wsccdata.label());
        wscc->getBusPorts().connect(wsccdata, lookup_bus);
        wscc->getPorts().connect(wsccdata, signal_connectors_);
      }

      // Add GENROU generators
      for (const auto& gendata : data.genrou)
      {
        auto* gen = new Genrou<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_connectors_);
      }

      // Add GENSAL generators
      for (const auto& gendata : data.gensal)
      {
        auto* gen = new Gensal<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_connectors_);
      }

      // Add classical generators
      for (const auto& gendata : data.genclassical)
      {
        auto* gen = new GenClassical<ScalarT, IdxT>(gendata);
        addComponent(gen, gendata.label());
        gen->getBusPorts().connect(gendata, lookup_bus);
        gen->getPorts().connect(gendata, signal_connectors_);
      }

      // Add GENPWFluxDecay machines
      for (const auto& genpwfluxdecaydata : data.genpwfluxdecay)
      {
        auto* genpwfluxdecay = new GenPwFluxDecay<ScalarT, IdxT>(genpwfluxdecaydata);
        addComponent(genpwfluxdecay, genpwfluxdecaydata.label());
        genpwfluxdecay->getBusPorts().connect(genpwfluxdecaydata, lookup_bus);
        genpwfluxdecay->getPorts().connect(genpwfluxdecaydata, signal_connectors_);
      }

      // Add GENPWTwoAxis machines
      for (const auto& genpwtwoaxisdata : data.genpwtwoaxis)
      {
        auto* genpwtwoaxis = new GenPwTwoAxis<ScalarT, IdxT>(genpwtwoaxisdata);
        addComponent(genpwtwoaxis, genpwtwoaxisdata.label());
        genpwtwoaxis->getBusPorts().connect(genpwtwoaxisdata, lookup_bus);
        genpwtwoaxis->getPorts().connect(genpwtwoaxisdata, signal_connectors_);
      }

      // Add GENQEC machines
      for (const auto& genqecdata : data.genqec)
      {
        auto* genqec = new Genqec<ScalarT, IdxT>(genqecdata);
        addComponent(genqec, genqecdata.label());
        genqec->getBusPorts().connect(genqecdata, lookup_bus);
        genqec->getPorts().connect(genqecdata, signal_connectors_);
      }

      // Add GENROE machines
      for (const auto& genroedata : data.genroe)
      {
        auto* genroe = new Genroe<ScalarT, IdxT>(genroedata);
        addComponent(genroe, genroedata.label());
        genroe->getBusPorts().connect(genroedata, lookup_bus);
        genroe->getPorts().connect(genroedata, signal_connectors_);
      }

      // Add GENSAE machines
      for (const auto& gensaedata : data.gensae)
      {
        auto* gensae = new Gensae<ScalarT, IdxT>(gensaedata);
        addComponent(gensae, gensaedata.label());
        gensae->getBusPorts().connect(gensaedata, lookup_bus);
        gensae->getPorts().connect(gensaedata, signal_connectors_);
      }

      // Add GENTPF machines
      for (const auto& gentpfdata : data.gentpf)
      {
        auto* gentpf = new Gentpf<ScalarT, IdxT>(gentpfdata);
        addComponent(gentpf, gentpfdata.label());
        gentpf->getBusPorts().connect(gentpfdata, lookup_bus);
        gentpf->getPorts().connect(gentpfdata, signal_connectors_);
      }

      // Add GENTPJ machines
      for (const auto& gentpjdata : data.gentpj)
      {
        auto* gentpj = new Gentpj<ScalarT, IdxT>(gentpjdata);
        addComponent(gentpj, gentpjdata.label());
        gentpj->getBusPorts().connect(gentpjdata, lookup_bus);
        gentpj->getPorts().connect(gentpjdata, signal_connectors_);
      }

      // Add GENTRA machines
      for (const auto& gentradata : data.gentra)
      {
        auto* gentra = new Gentra<ScalarT, IdxT>(gentradata);
        addComponent(gentra, gentradata.label());
        gentra->getBusPorts().connect(gentradata, lookup_bus);
        gentra->getPorts().connect(gentradata, signal_connectors_);
      }

      // Add REECB after its current-command and feedback producers because
      // components initialize in insertion order.
      for (const auto& reecbdata : data.reecb)
      {
        auto* reecb = new Reecb<ScalarT, IdxT>(reecbdata);
        addComponent(reecb, reecbdata.label());
        reecb->getBusPorts().connect(reecbdata, lookup_bus);

        reecb->getPorts().connect(reecbdata, signal_connectors_);
      }

      // Add WTGTA governors
      for (const auto& wtgtadata : data.wtgta)
      {
        auto* wtgta = new Wtgta<ScalarT, IdxT>(wtgtadata);
        addComponent(wtgta, wtgtadata.label());
        wtgta->getPorts().connect(wtgtadata, signal_connectors_);
      }

      // Add WTGARA controllers
      for (const auto& wtgaradata : data.wtgara)
      {
        auto* wtgara = new Wtgara<ScalarT, IdxT>(wtgaradata);
        addComponent(wtgara, wtgaradata.label());
        wtgara->getPorts().connect(wtgaradata, signal_connectors_);
      }

      // Add WTGTRQA controllers
      for (const auto& wtgtrqadata : data.wtgtrqa)
      {
        auto* wtgtrqa = new Wtgtrqa<ScalarT, IdxT>(wtgtrqadata);
        addComponent(wtgtrqa, wtgtrqadata.label());
        wtgtrqa->getPorts().connect(wtgtrqadata, signal_connectors_);
      }

      // Add WTGPTA controllers
      for (const auto& wtgptadata : data.wtgpta)
      {
        auto* wtgpta = new Wtgpta<ScalarT, IdxT>(wtgptadata);
        addComponent(wtgpta, wtgptadata.label());
        wtgpta->getPorts().connect(wtgptadata, signal_connectors_);
      }

      // Add WT2E1 controllers
      for (const auto& wt2e1data : data.wt2e1)
      {
        auto* wt2e1 = new Wt2e1<ScalarT, IdxT>(wt2e1data);
        addComponent(wt2e1, wt2e1data.label());
        wt2e1->getPorts().connect(wt2e1data, signal_connectors_);
      }

      // Add WT12T1 governors
      for (const auto& wt12t1data : data.wt12t1)
      {
        auto* wt12t1 = new Wt12t1<ScalarT, IdxT>(wt12t1data);
        addComponent(wt12t1, wt12t1data.label());
        wt12t1->getPorts().connect(wt12t1data, signal_connectors_);
      }

      // Add WT12A1 controllers
      for (const auto& wt12a1data : data.wt12a1)
      {
        auto* wt12a1 = new Wt12a1<ScalarT, IdxT>(wt12a1data);
        addComponent(wt12a1, wt12a1data.label());
        wt12a1->getPorts().connect(wt12a1data, signal_connectors_);
      }

      // Add WT3E1 controllers
      for (const auto& wt3e1data : data.wt3e1)
      {
        auto* wt3e1 = new Wt3e1<ScalarT, IdxT>(wt3e1data);
        addComponent(wt3e1, wt3e1data.label());
        wt3e1->getBusPorts().connect(wt3e1data, lookup_bus);
        wt3e1->getPorts().connect(wt3e1data, signal_connectors_);
      }

      // Add WT3T1 governors
      for (const auto& wt3t1data : data.wt3t1)
      {
        auto* wt3t1 = new Wt3t1<ScalarT, IdxT>(wt3t1data);
        addComponent(wt3t1, wt3t1data.label());
        wt3t1->getPorts().connect(wt3t1data, signal_connectors_);
      }

      // Add WT3P1 controllers
      for (const auto& wt3p1data : data.wt3p1)
      {
        auto* wt3p1 = new Wt3p1<ScalarT, IdxT>(wt3p1data);
        addComponent(wt3p1, wt3p1data.label());
        wt3p1->getPorts().connect(wt3p1data, signal_connectors_);
      }

      // Add PV1E controllers
      for (const auto& pv1edata : data.pv1e)
      {
        auto* pv1e = new Pv1e<ScalarT, IdxT>(pv1edata);
        addComponent(pv1e, pv1edata.label());
        pv1e->getBusPorts().connect(pv1edata, lookup_bus);
        pv1e->getPorts().connect(pv1edata, signal_connectors_);
      }

      // Add REECC controllers
      for (const auto& reeccdata : data.reecc)
      {
        auto* reecc = new Reecc<ScalarT, IdxT>(reeccdata);
        addComponent(reecc, reeccdata.label());
        reecc->getBusPorts().connect(reeccdata, lookup_bus);
        reecc->getPorts().connect(reeccdata, signal_connectors_);
      }

      // Add WT4E1 controllers
      for (const auto& wt4e1data : data.wt4e1)
      {
        auto* wt4e1 = new Wt4e1<ScalarT, IdxT>(wt4e1data);
        addComponent(wt4e1, wt4e1data.label());
        wt4e1->getBusPorts().connect(wt4e1data, lookup_bus);
        wt4e1->getPorts().connect(wt4e1data, signal_connectors_);
      }

      // Add Tgov1 governors
      for (const auto& govdata : data.gov)
      {
        auto* gov = new Tgov1<ScalarT, IdxT>(govdata);
        addComponent(gov, govdata.label());

        gov->getPorts().connect(govdata, signal_connectors_);
      }

      // Add GASTPTI governors
      for (const auto& gastptidata : data.gastpti)
      {
        auto* gastpti = new GastPti<ScalarT, IdxT>(gastptidata);
        addComponent(gastpti, gastptidata.label());

        gastpti->getPorts().connect(gastptidata, signal_connectors_);
      }

      // Add HYGOV governors
      for (const auto& hygovdata : data.hygov)
      {
        auto* hygov = new Hygov<ScalarT, IdxT>(hygovdata);
        addComponent(hygov, hygovdata.label());

        hygov->getPorts().connect(hygovdata, signal_connectors_);
      }

      // Add GASTGE governors
      for (const auto& gastgedata : data.gastge)
      {
        auto* gastge = new Gastge<ScalarT, IdxT>(gastgedata);
        addComponent(gastge, gastgedata.label());
        gastge->getPorts().connect(gastgedata, signal_connectors_);
      }

      // Add GPWSCC governors
      for (const auto& gpwsccdata : data.gpwscc)
      {
        auto* gpwscc = new Gpwscc<ScalarT, IdxT>(gpwsccdata);
        addComponent(gpwscc, gpwsccdata.label());
        gpwscc->getPorts().connect(gpwsccdata, signal_connectors_);
      }

      // Add HYG3 governors
      for (const auto& hyg3data : data.hyg3)
      {
        auto* hyg3 = new Hyg3<ScalarT, IdxT>(hyg3data);
        addComponent(hyg3, hyg3data.label());
        hyg3->getPorts().connect(hyg3data, signal_connectors_);
      }

      // Add HYGOVR governors
      for (const auto& hygovrdata : data.hygovr)
      {
        auto* hygovr = new Hygovr<ScalarT, IdxT>(hygovrdata);
        addComponent(hygovr, hygovrdata.label());
        hygovr->getPorts().connect(hygovrdata, signal_connectors_);
      }

      // Add IEEEG3 governors
      for (const auto& ieeeg3data : data.ieeeg3)
      {
        auto* ieeeg3 = new Ieeeg3<ScalarT, IdxT>(ieeeg3data);
        addComponent(ieeeg3, ieeeg3data.label());
        ieeeg3->getPorts().connect(ieeeg3data, signal_connectors_);
      }

      // Add IEESGO governors
      for (const auto& ieesgodata : data.ieesgo)
      {
        auto* ieesgo = new Ieesgo<ScalarT, IdxT>(ieesgodata);
        addComponent(ieesgo, ieesgodata.label());
        ieesgo->getPorts().connect(ieesgodata, signal_connectors_);
      }

      // Add ISOGOV1 governors
      for (const auto& isogov1data : data.isogov1)
      {
        auto* isogov1 = new Isogov1<ScalarT, IdxT>(isogov1data);
        addComponent(isogov1, isogov1data.label());
        isogov1->getPorts().connect(isogov1data, signal_connectors_);
      }

      // Add PIDGOV governors
      for (const auto& pidgovdata : data.pidgov)
      {
        auto* pidgov = new Pidgov<ScalarT, IdxT>(pidgovdata);
        addComponent(pidgov, pidgovdata.label());
        pidgov->getPorts().connect(pidgovdata, signal_connectors_);
      }

      // Add TURCZT governors
      for (const auto& turcztdata : data.turczt)
      {
        auto* turczt = new Turczt<ScalarT, IdxT>(turcztdata);
        addComponent(turczt, turcztdata.label());
        turczt->getPorts().connect(turcztdata, signal_connectors_);
      }

      // Add UCBGT governors
      for (const auto& ucbgtdata : data.ucbgt)
      {
        auto* ucbgt = new Ucbgt<ScalarT, IdxT>(ucbgtdata);
        addComponent(ucbgt, ucbgtdata.label());
        ucbgt->getPorts().connect(ucbgtdata, signal_connectors_);
      }

      // Add URGS3T governors
      for (const auto& urgs3tdata : data.urgs3t)
      {
        auto* urgs3t = new Urgs3t<ScalarT, IdxT>(urgs3tdata);
        addComponent(urgs3t, urgs3tdata.label());
        urgs3t->getPorts().connect(urgs3tdata, signal_connectors_);
      }

      // Add W2301 governors
      for (const auto& w2301data : data.w2301)
      {
        auto* w2301 = new W2301<ScalarT, IdxT>(w2301data);
        addComponent(w2301, w2301data.label());
        w2301->getPorts().connect(w2301data, signal_connectors_);
      }

      // Add WEHGOV governors
      for (const auto& wehgovdata : data.wehgov)
      {
        auto* wehgov = new Wehgov<ScalarT, IdxT>(wehgovdata);
        addComponent(wehgov, wehgovdata.label());
        wehgov->getPorts().connect(wehgovdata, signal_connectors_);
      }

      // Add WPIDHY governors
      for (const auto& wpidhydata : data.wpidhy)
      {
        auto* wpidhy = new Wpidhy<ScalarT, IdxT>(wpidhydata);
        addComponent(wpidhy, wpidhydata.label());
        wpidhy->getPorts().connect(wpidhydata, signal_connectors_);
      }

      // Add WSHYDD governors
      for (const auto& wshydddata : data.wshydd)
      {
        auto* wshydd = new Wshydd<ScalarT, IdxT>(wshydddata);
        addComponent(wshydd, wshydddata.label());
        wshydd->getPorts().connect(wshydddata, signal_connectors_);
      }

      // Add WSIEG1 governors
      for (const auto& wsieg1data : data.wsieg1)
      {
        auto* wsieg1 = new Wsieg1<ScalarT, IdxT>(wsieg1data);
        addComponent(wsieg1, wsieg1data.label());
        wsieg1->getPorts().connect(wsieg1data, signal_connectors_);
      }

      // Add IEEEST stabilizers before exciters that consume their output during
      // initialization.
      for (const auto& stabdata : data.stabilizer)
      {
        auto* stabilizer = new Ieeest<ScalarT, IdxT>(stabdata);
        addComponent(stabilizer, stabdata.label());
        stabilizer->getPorts().connect(stabdata, signal_connectors_);
      }

      // Add IEE2ST stabilizers
      for (const auto& iee2stdata : data.iee2st)
      {
        auto* iee2st = new Iee2st<ScalarT, IdxT>(iee2stdata);
        addComponent(iee2st, iee2stdata.label());
        iee2st->getBusPorts().connect(iee2stdata, lookup_bus);
        iee2st->getPorts().connect(iee2stdata, signal_connectors_);
      }

      // Add MAXEX2 limiters
      for (const auto& maxex2data : data.maxex2)
      {
        auto* maxex2 = new Maxex2<ScalarT, IdxT>(maxex2data);
        addComponent(maxex2, maxex2data.label());
        maxex2->getPorts().connect(maxex2data, signal_connectors_);
      }

      // Add MNLEX1 limiters
      for (const auto& mnlex1data : data.mnlex1)
      {
        auto* mnlex1 = new Mnlex1<ScalarT, IdxT>(mnlex1data);
        addComponent(mnlex1, mnlex1data.label());
        mnlex1->getBusPorts().connect(mnlex1data, lookup_bus);
        mnlex1->getPorts().connect(mnlex1data, signal_connectors_);
      }

      // Add OEL3C limiters
      for (const auto& oel3cdata : data.oel3c)
      {
        auto* oel3c = new Oel3c<ScalarT, IdxT>(oel3cdata);
        addComponent(oel3c, oel3cdata.label());
        oel3c->getPorts().connect(oel3cdata, signal_connectors_);
      }

      // Add PSS2A stabilizers
      for (const auto& pss2adata : data.pss2a)
      {
        auto* pss2a = new Pss2a<ScalarT, IdxT>(pss2adata);
        addComponent(pss2a, pss2adata.label());
        pss2a->getPorts().connect(pss2adata, signal_connectors_);
      }

      // Add PSS3B stabilizers
      for (const auto& pss3bdata : data.pss3b)
      {
        auto* pss3b = new Pss3b<ScalarT, IdxT>(pss3bdata);
        addComponent(pss3b, pss3bdata.label());
        pss3b->getPorts().connect(pss3bdata, signal_connectors_);
      }

      // Add PSS4B stabilizers
      for (const auto& pss4bdata : data.pss4b)
      {
        auto* pss4b = new Pss4b<ScalarT, IdxT>(pss4bdata);
        addComponent(pss4b, pss4bdata.label());
        pss4b->getPorts().connect(pss4bdata, signal_connectors_);
      }

      // Add PSS5C stabilizers
      for (const auto& pss5cdata : data.pss5c)
      {
        auto* pss5c = new Pss5c<ScalarT, IdxT>(pss5cdata);
        addComponent(pss5c, pss5cdata.label());
        pss5c->getPorts().connect(pss5cdata, signal_connectors_);
      }

      // Add PSSSH stabilizers
      for (const auto& pssshdata : data.psssh)
      {
        auto* psssh = new Psssh<ScalarT, IdxT>(pssshdata);
        addComponent(psssh, pssshdata.label());
        psssh->getPorts().connect(pssshdata, signal_connectors_);
      }

      // Add ST2CUT stabilizers
      for (const auto& st2cutdata : data.st2cut)
      {
        auto* st2cut = new St2cut<ScalarT, IdxT>(st2cutdata);
        addComponent(st2cut, st2cutdata.label());
        st2cut->getBusPorts().connect(st2cutdata, lookup_bus);
        st2cut->getPorts().connect(st2cutdata, signal_connectors_);
      }

      // Add STAB2A stabilizers
      for (const auto& stab2adata : data.stab2a)
      {
        auto* stab2a = new Stab2a<ScalarT, IdxT>(stab2adata);
        addComponent(stab2a, stab2adata.label());
        stab2a->getPorts().connect(stab2adata, signal_connectors_);
      }

      // Add STAB4 stabilizers
      for (const auto& stab4data : data.stab4)
      {
        auto* stab4 = new Stab4<ScalarT, IdxT>(stab4data);
        addComponent(stab4, stab4data.label());
        stab4->getPorts().connect(stab4data, signal_connectors_);
      }

      // Add STBSVC stabilizers
      for (const auto& stbsvcdata : data.stbsvc)
      {
        auto* stbsvc = new Stbsvc<ScalarT, IdxT>(stbsvcdata);
        addComponent(stbsvc, stbsvcdata.label());
        stbsvc->getPorts().connect(stbsvcdata, signal_connectors_);
      }

      // Add UEL1 limiters
      for (const auto& uel1data : data.uel1)
      {
        auto* uel1 = new Uel1<ScalarT, IdxT>(uel1data);
        addComponent(uel1, uel1data.label());
        uel1->getBusPorts().connect(uel1data, lookup_bus);
        uel1->getPorts().connect(uel1data, signal_connectors_);
      }

      // Add UEL2 limiters
      for (const auto& uel2data : data.uel2)
      {
        auto* uel2 = new Uel2<ScalarT, IdxT>(uel2data);
        addComponent(uel2, uel2data.label());
        uel2->getBusPorts().connect(uel2data, lookup_bus);
        uel2->getPorts().connect(uel2data, signal_connectors_);
      }

      for (const auto& excitedata : data.exciter)
      {
        auto* exciter = new Ieeet1<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_connectors_);
      }

      for (const auto& excitedata : data.esdc1a)
      {
        auto* exciter = new Esdc1a<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_connectors_);
      }

      for (const auto& excitedata : data.scrx)
      {
        auto* exciter = new Scrx<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_connectors_);
      }

      for (const auto& excitedata : data.sexspti)
      {
        auto* exciter = new SexsPti<ScalarT, IdxT>(excitedata);
        addComponent(exciter, excitedata.label());
        exciter->getBusPorts().connect(excitedata, lookup_bus);

        exciter->getPorts().connect(excitedata, signal_connectors_);
      }

      // Add EMAC1T exciters
      for (const auto& emac1tdata : data.emac1t)
      {
        auto* emac1t = new Emac1t<ScalarT, IdxT>(emac1tdata);
        addComponent(emac1t, emac1tdata.label());
        emac1t->getBusPorts().connect(emac1tdata, lookup_bus);
        emac1t->getPorts().connect(emac1tdata, signal_connectors_);
      }

      // Add ESAC1A exciters
      for (const auto& esac1adata : data.esac1a)
      {
        auto* esac1a = new Esac1a<ScalarT, IdxT>(esac1adata);
        addComponent(esac1a, esac1adata.label());
        esac1a->getBusPorts().connect(esac1adata, lookup_bus);
        esac1a->getPorts().connect(esac1adata, signal_connectors_);
      }

      // Add ESAC2A exciters
      for (const auto& esac2adata : data.esac2a)
      {
        auto* esac2a = new Esac2a<ScalarT, IdxT>(esac2adata);
        addComponent(esac2a, esac2adata.label());
        esac2a->getBusPorts().connect(esac2adata, lookup_bus);
        esac2a->getPorts().connect(esac2adata, signal_connectors_);
      }

      // Add ESAC3A exciters
      for (const auto& esac3adata : data.esac3a)
      {
        auto* esac3a = new Esac3a<ScalarT, IdxT>(esac3adata);
        addComponent(esac3a, esac3adata.label());
        esac3a->getBusPorts().connect(esac3adata, lookup_bus);
        esac3a->getPorts().connect(esac3adata, signal_connectors_);
      }

      // Add ESAC4A exciters
      for (const auto& esac4adata : data.esac4a)
      {
        auto* esac4a = new Esac4a<ScalarT, IdxT>(esac4adata);
        addComponent(esac4a, esac4adata.label());
        esac4a->getBusPorts().connect(esac4adata, lookup_bus);
        esac4a->getPorts().connect(esac4adata, signal_connectors_);
      }

      // Add ESAC5A exciters
      for (const auto& esac5adata : data.esac5a)
      {
        auto* esac5a = new Esac5a<ScalarT, IdxT>(esac5adata);
        addComponent(esac5a, esac5adata.label());
        esac5a->getBusPorts().connect(esac5adata, lookup_bus);
        esac5a->getPorts().connect(esac5adata, signal_connectors_);
      }

      // Add ESAC7B exciters
      for (const auto& esac7bdata : data.esac7b)
      {
        auto* esac7b = new Esac7b<ScalarT, IdxT>(esac7bdata);
        addComponent(esac7b, esac7bdata.label());
        esac7b->getBusPorts().connect(esac7bdata, lookup_bus);
        esac7b->getPorts().connect(esac7bdata, signal_connectors_);
      }

      // Add ESAC8B exciters
      for (const auto& esac8bdata : data.esac8b)
      {
        auto* esac8b = new Esac8b<ScalarT, IdxT>(esac8bdata);
        addComponent(esac8b, esac8bdata.label());
        esac8b->getBusPorts().connect(esac8bdata, lookup_bus);
        esac8b->getPorts().connect(esac8bdata, signal_connectors_);
      }

      // Add ESDC3A exciters
      for (const auto& esdc3adata : data.esdc3a)
      {
        auto* esdc3a = new Esdc3a<ScalarT, IdxT>(esdc3adata);
        addComponent(esdc3a, esdc3adata.label());
        esdc3a->getBusPorts().connect(esdc3adata, lookup_bus);
        esdc3a->getPorts().connect(esdc3adata, signal_connectors_);
      }

      // Add ESDC4B exciters
      for (const auto& esdc4bdata : data.esdc4b)
      {
        auto* esdc4b = new Esdc4b<ScalarT, IdxT>(esdc4bdata);
        addComponent(esdc4b, esdc4bdata.label());
        esdc4b->getBusPorts().connect(esdc4bdata, lookup_bus);
        esdc4b->getPorts().connect(esdc4bdata, signal_connectors_);
      }

      // Add ESST1A exciters
      for (const auto& esst1adata : data.esst1a)
      {
        auto* esst1a = new Esst1a<ScalarT, IdxT>(esst1adata);
        addComponent(esst1a, esst1adata.label());
        esst1a->getBusPorts().connect(esst1adata, lookup_bus);
        esst1a->getPorts().connect(esst1adata, signal_connectors_);
      }

      // Add ESST2A exciters
      for (const auto& esst2adata : data.esst2a)
      {
        auto* esst2a = new Esst2a<ScalarT, IdxT>(esst2adata);
        addComponent(esst2a, esst2adata.label());
        esst2a->getBusPorts().connect(esst2adata, lookup_bus);
        esst2a->getPorts().connect(esst2adata, signal_connectors_);
      }

      // Add ESST3A exciters
      for (const auto& esst3adata : data.esst3a)
      {
        auto* esst3a = new Esst3a<ScalarT, IdxT>(esst3adata);
        addComponent(esst3a, esst3adata.label());
        esst3a->getBusPorts().connect(esst3adata, lookup_bus);
        esst3a->getPorts().connect(esst3adata, signal_connectors_);
      }

      // Add ESST5B exciters
      for (const auto& esst5bdata : data.esst5b)
      {
        auto* esst5b = new Esst5b<ScalarT, IdxT>(esst5bdata);
        addComponent(esst5b, esst5bdata.label());
        esst5b->getBusPorts().connect(esst5bdata, lookup_bus);
        esst5b->getPorts().connect(esst5bdata, signal_connectors_);
      }

      // Add ESST6B exciters
      for (const auto& esst6bdata : data.esst6b)
      {
        auto* esst6b = new Esst6b<ScalarT, IdxT>(esst6bdata);
        addComponent(esst6b, esst6bdata.label());
        esst6b->getBusPorts().connect(esst6bdata, lookup_bus);
        esst6b->getPorts().connect(esst6bdata, signal_connectors_);
      }

      // Add ESST7B exciters
      for (const auto& esst7bdata : data.esst7b)
      {
        auto* esst7b = new Esst7b<ScalarT, IdxT>(esst7bdata);
        addComponent(esst7b, esst7bdata.label());
        esst7b->getBusPorts().connect(esst7bdata, lookup_bus);
        esst7b->getPorts().connect(esst7bdata, signal_connectors_);
      }

      // Add EX2000 exciters
      for (const auto& ex2000data : data.ex2000)
      {
        auto* ex2000 = new Ex2000<ScalarT, IdxT>(ex2000data);
        addComponent(ex2000, ex2000data.label());
        ex2000->getBusPorts().connect(ex2000data, lookup_bus);
        ex2000->getPorts().connect(ex2000data, signal_connectors_);
      }

      // Add EXBAS exciters
      for (const auto& exbasdata : data.exbas)
      {
        auto* exbas = new Exbas<ScalarT, IdxT>(exbasdata);
        addComponent(exbas, exbasdata.label());
        exbas->getBusPorts().connect(exbasdata, lookup_bus);
        exbas->getPorts().connect(exbasdata, signal_connectors_);
      }

      // Add EXBBC exciters
      for (const auto& exbbcdata : data.exbbc)
      {
        auto* exbbc = new Exbbc<ScalarT, IdxT>(exbbcdata);
        addComponent(exbbc, exbbcdata.label());
        exbbc->getBusPorts().connect(exbbcdata, lookup_bus);
        exbbc->getPorts().connect(exbbcdata, signal_connectors_);
      }

      // Add EXELI exciters
      for (const auto& exelidata : data.exeli)
      {
        auto* exeli = new Exeli<ScalarT, IdxT>(exelidata);
        addComponent(exeli, exelidata.label());
        exeli->getBusPorts().connect(exelidata, lookup_bus);
        exeli->getPorts().connect(exelidata, signal_connectors_);
      }

      // Add EXST2 exciters
      for (const auto& exst2data : data.exst2)
      {
        auto* exst2 = new Exst2<ScalarT, IdxT>(exst2data);
        addComponent(exst2, exst2data.label());
        exst2->getBusPorts().connect(exst2data, lookup_bus);
        exst2->getPorts().connect(exst2data, signal_connectors_);
      }

      // Add EXST3 exciters
      for (const auto& exst3data : data.exst3)
      {
        auto* exst3 = new Exst3<ScalarT, IdxT>(exst3data);
        addComponent(exst3, exst3data.label());
        exst3->getBusPorts().connect(exst3data, lookup_bus);
        exst3->getPorts().connect(exst3data, signal_connectors_);
      }

      // Add IEEET3 exciters
      for (const auto& ieeet3data : data.ieeet3)
      {
        auto* ieeet3 = new Ieeet3<ScalarT, IdxT>(ieeet3data);
        addComponent(ieeet3, ieeet3data.label());
        ieeet3->getBusPorts().connect(ieeet3data, lookup_bus);
        ieeet3->getPorts().connect(ieeet3data, signal_connectors_);
      }

      // Add IVOEX exciters
      for (const auto& ivoexdata : data.ivoex)
      {
        auto* ivoex = new Ivoex<ScalarT, IdxT>(ivoexdata);
        addComponent(ivoex, ivoexdata.label());
        ivoex->getBusPorts().connect(ivoexdata, lookup_bus);
        ivoex->getPorts().connect(ivoexdata, signal_connectors_);
      }

      // Add REXS exciters
      for (const auto& rexsdata : data.rexs)
      {
        auto* rexs = new Rexs<ScalarT, IdxT>(rexsdata);
        addComponent(rexs, rexsdata.label());
        rexs->getBusPorts().connect(rexsdata, lookup_bus);
        rexs->getPorts().connect(rexsdata, signal_connectors_);
      }

      // Add TEXS exciters
      for (const auto& texsdata : data.texs)
      {
        auto* texs = new Texs<ScalarT, IdxT>(texsdata);
        addComponent(texs, texsdata.label());
        texs->getBusPorts().connect(texsdata, lookup_bus);
        texs->getPorts().connect(texsdata, signal_connectors_);
      }

      // Add URST5T exciters
      for (const auto& urst5tdata : data.urst5t)
      {
        auto* urst5t = new Urst5t<ScalarT, IdxT>(urst5tdata);
        addComponent(urst5t, urst5tdata.label());
        urst5t->getBusPorts().connect(urst5tdata, lookup_bus);
        urst5t->getPorts().connect(urst5tdata, signal_connectors_);
      }

      // Add REPCA plant controllers after the signal producers they read at
      // initialization
      for (const auto& repcadata : data.repca)
      {
        auto* repca = new Repca<ScalarT, IdxT>(repcadata);
        addComponent(repca, repcadata.label());
        repca->getBusPorts().connect(repcadata, lookup_bus);

        repca->getPorts().connect(repcadata, signal_connectors_);
      }

      // Add LCFB1 controllers
      for (const auto& lcfb1data : data.lcfb1)
      {
        auto* lcfb1 = new Lcfb1<ScalarT, IdxT>(lcfb1data);
        addComponent(lcfb1, lcfb1data.label());
        lcfb1->getPorts().connect(lcfb1data, signal_connectors_);
      }

      // Add VAR2 controllers
      for (const auto& var2data : data.var2)
      {
        auto* var2 = new Var2<ScalarT, IdxT>(var2data);
        addComponent(var2, var2data.label());
        var2->getBusPorts().connect(var2data, lookup_bus);
        var2->getPorts().connect(var2data, signal_connectors_);
      }

      // Add constant signal sources
      for (const auto& srcdata : data.constant_source)
      {
        auto* source = new ConstantSignalSource<ScalarT, IdxT>(srcdata);
        addComponent(source, srcdata.label());
        source->getPorts().connect(srcdata, signal_connectors_);
      }

      // Add constant signal sources
      for (const auto& srcdata : data.function_source)
      {
        auto* source = new FunctionSignalSource<ScalarT, IdxT>(srcdata);
        addComponent(source, srcdata.label());
        source->getPorts().connect(srcdata, signal_connectors_);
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
     * verification, or sparse Jacobian discovery fails.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::allocate()
    {
      if (parent_ != nullptr)
      {
        Log::error() << "A subsystem is allocated by its top-level system\n";
        throw std::runtime_error("SystemModel allocation failed");
      }

      computeSize();

      this->allocateVectors();

      if (y_.getSize() != size_
          || yp_.getSize() != size_
          || w_.getSize() != w_size_
          || f_.getSize() != size_
          || h_.getSize() != h_size_
          || abs_tol_.getSize() != size_)
      {
        Log::error() << "SystemModel vector sizes do not match the system size\n";
        throw std::runtime_error("SystemModel allocation failed");
      }

      // Computed outputs use indices beyond the solver variables. Components
      // replace these with destination rows for terms added directly to f.
      auto* h_indices = h_indices_.getData();
      if (h_size_ != 0)
      {
        std::iota(h_indices, h_indices + h_size_, size_);
      }
      h_indices_.setDataUpdated();

      IdxT next_signal = size_ + h_size_;
      bindChildren(0, next_signal);

      // Verify component configuration
      if (!this->verifyAndLog())
      {
        throw std::runtime_error("SystemModel allocation failed");
      }

      // All signal sources and bus connections have been verified.
      if (this->setIndices() != 0)
      {
        throw std::runtime_error("SystemModel allocation failed");
      }

      // Sparse-pattern discovery requires an initialized operating point.
      // @todo Replace with a sparsity analysis that sets the NNZ and allocates
      // the Jacobian without needing the Jacobian values.
      if (hasJacobian())
      {
        const char* operation = "initialization";
        int         status    = initialize();

        if (status == 0)
        {
          operation = "residual evaluation";
          status    = evaluateResidual();
        }

        if (status == 0)
        {
          operation = "Jacobian evaluation";
          status    = evaluateJacobian();
        }

        if (status != 0)
        {
          Log::error() << "System model " << operation
                       << " failed with status " << status << "\n";
          throw std::runtime_error("SystemModel allocation failed");
        }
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
      size_   = 0;
      w_size_ = 0;
      h_size_ = 0;

      for (const auto& bus : buses_)
      {
        size_ += bus->size();
      }

      for (const auto& component : components_)
      {
        size_   += component->size();
        w_size_ += component->inputSize();
        h_size_ += component->couplingSize();
      }

      for (const auto& subsystem : subsystems_)
      {
        size_   += subsystem->computeSize();
        w_size_ += subsystem->inputSize();
        h_size_ += subsystem->couplingSize();
      }

      return size_;
    }

    /**
     * @brief Bind buses, components and subsystems to this system's vectors
     *
     * @param[in] global_offset - Global index of this system's first variable
     * @param[in,out] next_signal - Next index available for a bus current sum
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::bindChildren(IdxT global_offset, IdxT& next_signal)
    {
      offset_ = global_offset;

      // Reconnecting a bus port can change sparsity without changing vector sizes.
      this->resetJacobian();
      jacobian_factors_.clear();
      jacobian_offsets_.clear();
      current_sums_.clear();

      auto bind_indices = [](auto& indices, IdxT* data, IdxT start, IdxT count)
      {
        if (indices.setData(count ? data + start : nullptr, count) != 0)
        {
          throw std::runtime_error("Failed to bind system indices");
        }
      };

      auto* y_indices = y_indices_.getData();
      auto* w_indices = w_indices_.getData();
      auto* f_indices = f_indices_.getData();
      auto* h_indices = h_indices_.getData();

      IdxT offset   = 0;
      IdxT w_offset = 0;
      IdxT h_offset = 0;

      for (const auto& bus : buses_)
      {
        const int bind_status = bus->bind(y_, yp_, f_, abs_tol_, offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind bus vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        bind_indices(bus->y_indices_, y_indices, offset, bus->size());
        bind_indices(bus->f_indices_, f_indices, offset, bus->size());

        bus->setIndices(next_signal);
        if (bus->BusType() == BusT::BusTypeT::SIGNAL_VOLTAGE_IN)
        {
          const auto [ir, ii] = bus->getCurrentIndices();
          if (ir != INVALID_INDEX<IdxT>)
          {
            current_sums_[ir].value = &bus->Ir();
          }
          if (ii != INVALID_INDEX<IdxT>)
          {
            current_sums_[ii].value = &bus->Ii();
          }
        }
        if (bus->allocate() != 0)
        {
          Log::error() << "Failed to allocate bus data\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        offset += bus->size();
      }

      for (const auto& component : components_)
      {
        component->resetJacobian();
        const int bind_status = component->bind(y_, yp_, w_, f_, h_, abs_tol_, offset, w_offset, h_offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind component vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        bind_indices(component->y_indices_, y_indices, offset, component->size());
        bind_indices(component->w_indices_, w_indices, w_offset, component->inputSize());
        bind_indices(component->f_indices_, f_indices, offset, component->size());
        bind_indices(component->h_indices_, h_indices, h_offset, component->couplingSize());

        if (component->allocate() != 0)
        {
          Log::error() << "Failed to allocate component data\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        offset   += component->size();
        w_offset += component->inputSize();
        h_offset += component->couplingSize();
      }

      for (const auto& subsystem : subsystems_)
      {
        const int bind_status = subsystem->bind(y_, yp_, w_, f_, h_, abs_tol_, offset, w_offset, h_offset);
        if (bind_status != 0)
        {
          Log::error() << "Failed to bind subsystem vectors to system storage\n";
          throw std::runtime_error("SystemModel allocation failed");
        }

        bind_indices(subsystem->y_indices_, y_indices, offset, subsystem->size());
        bind_indices(subsystem->w_indices_, w_indices, w_offset, subsystem->inputSize());
        bind_indices(subsystem->f_indices_, f_indices, offset, subsystem->size());
        bind_indices(subsystem->h_indices_, h_indices, h_offset, subsystem->couplingSize());
        subsystem->allocateVectors();
        subsystem->bindChildren(global_offset + offset, next_signal);

        offset   += subsystem->size();
        w_offset += subsystem->inputSize();
        h_offset += subsystem->couplingSize();
      }

      if (offset != size_ || w_offset != w_size_ || h_offset != h_size_)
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
      if (parent_ == nullptr)
      {
        checkUniqueIds(checks);
      }

      for (const auto* bus : buses_)
      {
        if (bus->parent_ != this)
        {
          checks.fail("Bus already belongs to another system");
        }
        const auto bus_checks = bus->verify();
        for (const auto& error : bus_checks.errors())
        {
          checks.fail(std::format("bus {}: {}", bus->busID(), error));
        }
      }

      // Verify components
      for (const auto& component : components_)
      {
        if (component->parent_ != this)
        {
          checks.fail("Component already belongs to another system");
        }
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
     * @brief Map external variables and coupling terms, then order device evaluations.
     *
     * @pre All variable indices are assigned and the configuration is verified.
     *
     * Signal connectors belong to one system, so each signal source and its
     * inputs are in the same subsystem.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setIndices()
    {
      // A voltage-output bus reads incoming currents before the voltage-input
      // bus resets them for scatter. Preserve the original storage order.
      residual_buses_ = buses_;
      if (!current_sums_.empty())
      {
        std::stable_partition(residual_buses_.begin(), residual_buses_.end(), [](const auto* bus)
                              { return bus->BusType() != BusT::BusTypeT::SIGNAL_VOLTAGE_IN; });
      }
      for (auto& entry : current_sums_)
      {
        entry.second.terms.clear();
      }

      for (const auto& component : components_)
      {
        const int status = component->setIndices();
        if (status != 0)
        {
          Log::error() << "Failed to set indices of component "
                       << component->getGridKitComponentID() << '\n';
          return status;
        }
      }

      // Signal sources and consumers share a system. Keep initialization and
      // storage order unchanged, and order residuals by their computed inputs.
      levels_.clear();
      std::set<IdxT> inputs;
      for (const auto* component : components_)
      {
        const auto* w_indices = component->w_indices_.getData();
        for (IdxT j = 0; j < component->inputSize(); ++j)
        {
          const auto index = w_indices[j];
          if (index != INVALID_INDEX<IdxT> && index >= offset_ + size_)
          {
            inputs.insert(index);
          }
        }
      }

      // A branch current can have its own outlet and also enter a bus sum.
      for (const auto& [index, sum] : current_sums_)
      {
        if (inputs.contains(index))
        {
          for (const auto& [source, term] : sum.terms)
          {
            inputs.insert(source);
          }
        }
      }

      std::multiset<IdxT> pending;
      for (const auto* component : components_)
      {
        const auto* h_indices = component->h_indices_.getData();
        for (IdxT j = 0; j < component->couplingSize(); ++j)
        {
          const auto index = h_indices[j];
          if (inputs.contains(index))
          {
            pending.insert(index);
          }
        }
      }

      auto ready = [&](const ComponentT* component)
      {
        const auto* w_indices = component->w_indices_.getData();
        for (IdxT j = 0; j < component->inputSize(); ++j)
        {
          if (auto sum = current_sums_.find(w_indices[j]); sum != current_sums_.end())
          {
            for (const auto& [source, term] : sum->second.terms)
            {
              if (pending.contains(source))
              {
                return false;
              }
            }
          }
          else if (pending.contains(w_indices[j]))
          {
            return false;
          }
        }
        return true;
      };

      auto remaining = components_;
      auto first     = remaining.begin();
      while (first != remaining.end())
      {
        auto next = std::stable_partition(first, remaining.end(), ready);
        if (next == first)
        {
          Log::error() << "Cyclic dependency between computed signals\n";
          return 1;
        }

        auto& level = levels_.emplace_back();
        level.components.assign(first, next);
        for (; first != next; ++first)
        {
          const auto* w_indices = (*first)->w_indices_.getData();
          for (IdxT j = 0; j < (*first)->inputSize(); ++j)
          {
            auto sum = current_sums_.find(w_indices[j]);
            if (sum != current_sums_.end() && std::find(level.currents.begin(), level.currents.end(), &sum->second) == level.currents.end())
            {
              level.currents.push_back(&sum->second);
            }
          }
          bool        publishes = false;
          const auto* h_indices = (*first)->h_indices_.getData();
          for (IdxT j = 0; j < (*first)->couplingSize(); ++j)
          {
            if (auto it = pending.find(h_indices[j]); it != pending.end())
            {
              pending.erase(it);
              publishes = true;
            }
          }
          if (publishes)
          {
            level.producers.push_back(*first);
          }
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        const int status = subsystem->setIndices();
        if (status != 0)
        {
          Log::error() << "Failed to set indices in subsystem "
                       << subsystem->getGridKitComponentID() << '\n';
          return status;
        }
      }

      w_indices_.setDataUpdated();
      h_indices_.setDataUpdated();
      return 0;
    }

    /**
     * @brief Initialize buses first, then all the other components.
     *
     * @pre All buses and components must be allocated at this point.
     * @pre Bus variables are written before component variables in the
     * system variable vector.
     *
     * Buses must be initialized before other components, because other
     * components may write to buses during the initialization.
     *
     * Also, generators may write to control devices (e.g. governors,
     * exciters, etc.) during the initialization.
     *
     * @todo Implement writing to system vectors in a thread-safe way.
     *
     * @note Currently assuming each component stores variables contiguously in memory and
     * that these are simply concatenated in the global system.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initialize()
    {
      for (const auto& bus : buses_)
      {
        const int status = bus->initialize();
        if (status != 0)
        {
          return status;
        }
      }

      for (const auto& component : components_)
      {
        const int status = component->initialize();
        if (status != 0)
        {
          return status;
        }
      }

      // Subsystem devices need the external buses initialized above.
      for (const auto& subsystem : subsystems_)
      {
        const int status = subsystem->initialize();
        if (status != 0)
        {
          return status;
        }
      }

      y_.setDataUpdated();
      yp_.setDataUpdated();
      w_.setDataUpdated();
      h_.setDataUpdated();

      // For DependencyTracking::Variable, set variable numbers at the top level
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        if (parent_ == nullptr)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }
      }

      return 0;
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

    /**
     * @brief Add a destination for the monitored variables
     *
     * Call once for each destination. Every sink receives all monitored
     * variables.
     *
     * @param[in] spec Format, file name, delimiter and layout of the sink. An
     * empty file name selects the standard output.
     *
     * @return 0 on success, 1 if the system is already allocated.
     *
     * @pre The system is not allocated. `allocate()` opens the sinks and
     * writes their headers.
     * @post On failure, no sink is added.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::addMonitorSink(
        const Model::VariableMonitorBase::SinkSpec& spec)
    {
      if (allocated_)
      {
        Log::error() << "Monitor sinks must be added before allocate()\n";
        return 1;
      }

      monitor_->addSink(spec);
      return 0;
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

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateResidual()
    {
      gather();
      const int status = evaluateInternalResidual();
      if (status != 0)
      {
        return status;
      }
      scatter();

      w_.setDataUpdated();
      f_.setDataUpdated();
      h_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::gather()
    {
      if (!levels_.empty())
      {
        for (auto* sum : levels_.front().currents)
        {
          sum->evaluate();
        }
        for (auto* component : levels_.front().components)
        {
          component->gather();
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->gather();
      }
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateInternalResidual()
    {
      for (size_t i = 0; i < levels_.size(); ++i)
      {
        if (i != 0)
        {
          for (auto* sum : levels_[i].currents)
          {
            sum->evaluate();
          }
        }
        for (auto* component : levels_[i].components)
        {
          if (i != 0)
          {
            component->gather();
          }
          const int status = component->evaluateResidual();
          if (status != 0)
          {
            return status;
          }
        }
      }
      for (auto* subsystem : subsystems_)
      {
        const int status = subsystem->evaluateInternalResidual();
        if (status != 0)
        {
          return status;
        }
      }

      // Read published current sums before their buses reset for scatter.
      for (const auto& [index, sum] : current_sums_)
      {
        sum.evaluate();
      }
      for (auto* bus : residual_buses_)
      {
        const int status = bus->evaluateResidual();
        if (status != 0)
        {
          return status;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::scatter()
    {
      for (const auto& component : components_)
      {
        component->scatter();
      }

      scattering_ = true;
      for (const auto& subsystem : subsystems_)
      {
        subsystem->scatter();
      }
      scattering_ = false;

      for (const auto& bus : buses_)
      {
        if (bus->size() != 0)
        {
          bus->getResidual().setDataUpdated();
        }
      }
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
      bus->parent_                       = this;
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
      component->parent_ = this;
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
      if (subsystem == nullptr || subsystem == this || subsystem->parent_ != nullptr)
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

      subsystem->parent_ = this;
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

        for (const auto* node : system->signal_connectors_.nodes())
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
    SystemModel<scalar_type, index_type>::SignalConnectorT*
    SystemModel<scalar_type, index_type>::getSignalConnector(IdxT signal_id)
    {
      SignalConnectorT* node = findSignalConnector(signal_id);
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
    SystemModel<scalar_type, index_type>::SignalConnectorT*
    SystemModel<scalar_type, index_type>::findSignalConnector(IdxT signal_id)
    {
      SignalConnectorT* node = signal_connectors_.find(signal_id);
      for (IdxT subsystem = 0; node == nullptr && subsystem < numSubsystems(); ++subsystem)
      {
        node = subsystems_[subsystem]->findSignalConnector(signal_id);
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
