#pragma once

#include <cstddef>
#include <type_traits>

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageOut/BusSignalVoltageOut.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1/Lcfb1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX1/Mnlex1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL3C/Oel3c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PV1E/Pv1e.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECC/Reecc.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL1/Uel1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2/Uel2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR2/Var2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT12A1/Wt12a1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2E1/Wt2e1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3E1/Wt3e1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3P1/Wt3p1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E1/Wt4e1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGARA/Wtgara.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTA/Wtgpta.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/Wtgtrqa.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CBEST/Cbest.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CIMTR3/Cimtr3.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSTATT/Cstatt.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN1/Csvgn1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PV1G/Pv1g.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PVD1/Pvd1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCC/Regcc.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMB1/Regfmb1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/Svcwsc.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G1/Wt2g1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G1/Wt3g1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT4G1/Wt4g1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EMAC1T/Emac1t.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC1A/Esac1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC2A/Esac2a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC3A/Esac3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC4A/Esac4a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC5A/Esac5a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC7B/Esac7b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC8B/Esac8b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC3A/Esdc3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC4B/Esdc4b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST1A/Esst1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST2A/Esst2a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST3A/Esst3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST5B/Esst5b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST6B/Esst6b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBAS/Exbas.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBBC/Exbbc.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXELI/Exeli.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST2/Exst2.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST3/Exst3.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET3/Ieeet3.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IVOEX/Ivoex.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/Rexs.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/Scrx.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/TEXS/Texs.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/URST5T/Urst5t.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTGE/Gastge.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GPWSCC/Gpwscc.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYG3/Hyg3.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVR/Hygovr.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3/Ieeeg3.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGO/Ieesgo.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/ISOGOV1/Isogov1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/PIDGOV/Pidgov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TURCZT/Turczt.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCBGT/Ucbgt.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/URGS3T/Urgs3t.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/W2301/W2301.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WEHGOV/Wehgov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WPIDHY/Wpidhy.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSHYDD/Wshydd.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSIEG1/Wsieg1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT12T1/Wt12t1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT3T1/Wt3t1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTGTA/Wtgta.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5/Cim5.hpp>
#include <GridKit/Model/PhasorDynamics/Load/DLIGHT/Dlight.hpp>
#include <GridKit/Model/PhasorDynamics/Load/EXTL/Extl.hpp>
#include <GridKit/Model/PhasorDynamics/Load/IEEL/Ieel.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDFR/Ldfr.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIP.hpp>
#include <GridKit/Model/PhasorDynamics/Load/WSCC/Wscc.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEE2ST/Iee2st.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/Ieeest.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS2A/Pss2a.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3B/Pss3b.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS4B/Pss4b.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS5C/Pss5c.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSH/Psssh.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/ST2CUT/St2cut.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB2A/Stab2a.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB4/Stab4.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STBSVC/Stbsvc.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENPWFluxDecay/GenPwFluxDecay.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENPWTwoAxis/GenPwTwoAxis.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENQEC/Genqec.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROE/Genroe.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAE/Gensae.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPF/Gentpf.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPJ/Gentpj.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTRA/Gentra.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/ScalarTraits.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Enumerates component model types that have a manifest.
    template <typename scalar_type = double, typename index_type = size_t>
    struct ComponentLibrary
    {
      /// Visit each component in the library, with the context of its model type, data type, and manifest.
      template <typename visitor_type>
      static constexpr void forEach(visitor_type&& visit)
      {
        using ScalarT = scalar_type;
        using IdxT    = index_type;
        using RealT   = typename ScalarTraits<ScalarT>::RealT;

        visit(std::type_identity<Converter::Regca<ScalarT, IdxT>>{},
              std::type_identity<Converter::RegcaData<RealT, IdxT>>{},
              Converter::REGCA_MANIFEST);
        visit(std::type_identity<Converter::Cbest<ScalarT, IdxT>>{},
              std::type_identity<Converter::CbestData<RealT, IdxT>>{},
              Converter::CBEST_MANIFEST);
        visit(std::type_identity<Converter::Cimtr3<ScalarT, IdxT>>{},
              std::type_identity<Converter::Cimtr3Data<RealT, IdxT>>{},
              Converter::CIMTR3_MANIFEST);
        visit(std::type_identity<Converter::Cstatt<ScalarT, IdxT>>{},
              std::type_identity<Converter::CstattData<RealT, IdxT>>{},
              Converter::CSTATT_MANIFEST);
        visit(std::type_identity<Converter::Csvgn1<ScalarT, IdxT>>{},
              std::type_identity<Converter::Csvgn1Data<RealT, IdxT>>{},
              Converter::CSVGN1_MANIFEST);
        visit(std::type_identity<Converter::Pv1g<ScalarT, IdxT>>{},
              std::type_identity<Converter::Pv1gData<RealT, IdxT>>{},
              Converter::PV1G_MANIFEST);
        visit(std::type_identity<Converter::Pvd1<ScalarT, IdxT>>{},
              std::type_identity<Converter::Pvd1Data<RealT, IdxT>>{},
              Converter::PVD1_MANIFEST);
        visit(std::type_identity<Converter::Regcc<ScalarT, IdxT>>{},
              std::type_identity<Converter::RegccData<RealT, IdxT>>{},
              Converter::REGCC_MANIFEST);
        visit(std::type_identity<Converter::Regfma1<ScalarT, IdxT>>{},
              std::type_identity<Converter::Regfma1Data<RealT, IdxT>>{},
              Converter::REGFMA1_MANIFEST);
        visit(std::type_identity<Converter::Regfmb1<ScalarT, IdxT>>{},
              std::type_identity<Converter::Regfmb1Data<RealT, IdxT>>{},
              Converter::REGFMB1_MANIFEST);
        visit(std::type_identity<Converter::Svcwsc<ScalarT, IdxT>>{},
              std::type_identity<Converter::SvcwscData<RealT, IdxT>>{},
              Converter::SVCWSC_MANIFEST);
        visit(std::type_identity<Converter::Wt2g1<ScalarT, IdxT>>{},
              std::type_identity<Converter::Wt2g1Data<RealT, IdxT>>{},
              Converter::WT2G1_MANIFEST);
        visit(std::type_identity<Converter::Wt3g1<ScalarT, IdxT>>{},
              std::type_identity<Converter::Wt3g1Data<RealT, IdxT>>{},
              Converter::WT3G1_MANIFEST);
        visit(std::type_identity<Converter::Wt4g1<ScalarT, IdxT>>{},
              std::type_identity<Converter::Wt4g1Data<RealT, IdxT>>{},
              Converter::WT4G1_MANIFEST);
        visit(std::type_identity<Branch<ScalarT, IdxT>>{},
              std::type_identity<BranchData<RealT, IdxT>>{},
              BRANCH_MANIFEST);
        visit(std::type_identity<LoadZ<ScalarT, IdxT>>{},
              std::type_identity<LoadZData<RealT, IdxT>>{},
              LOADZ_MANIFEST);
        visit(std::type_identity<LoadZIP<ScalarT, IdxT>>{},
              std::type_identity<LoadZIPData<RealT, IdxT>>{},
              LOADZIP_MANIFEST);
        visit(std::type_identity<Cim5<ScalarT, IdxT>>{},
              std::type_identity<Cim5Data<RealT, IdxT>>{},
              CIM5_MANIFEST);
        visit(std::type_identity<Dlight<ScalarT, IdxT>>{},
              std::type_identity<DlightData<RealT, IdxT>>{},
              DLIGHT_MANIFEST);
        visit(std::type_identity<Extl<ScalarT, IdxT>>{},
              std::type_identity<ExtlData<RealT, IdxT>>{},
              EXTL_MANIFEST);
        visit(std::type_identity<Ieel<ScalarT, IdxT>>{},
              std::type_identity<IeelData<RealT, IdxT>>{},
              IEEL_MANIFEST);
        visit(std::type_identity<Ldfr<ScalarT, IdxT>>{},
              std::type_identity<LdfrData<RealT, IdxT>>{},
              LDFR_MANIFEST);
        visit(std::type_identity<Wscc<ScalarT, IdxT>>{},
              std::type_identity<WsccData<RealT, IdxT>>{},
              WSCC_MANIFEST);
        visit(std::type_identity<Genrou<ScalarT, IdxT>>{},
              std::type_identity<GenrouData<RealT, IdxT>>{},
              GENROU_MANIFEST);
        visit(std::type_identity<Gensal<ScalarT, IdxT>>{},
              std::type_identity<GensalData<RealT, IdxT>>{},
              GENSAL_MANIFEST);
        visit(std::type_identity<GenClassical<ScalarT, IdxT>>{},
              std::type_identity<GenClassicalData<RealT, IdxT>>{},
              GENCLASSICAL_MANIFEST);
        visit(std::type_identity<GenPwFluxDecay<ScalarT, IdxT>>{},
              std::type_identity<GenPwFluxDecayData<RealT, IdxT>>{},
              GENPWFLUXDECAY_MANIFEST);
        visit(std::type_identity<GenPwTwoAxis<ScalarT, IdxT>>{},
              std::type_identity<GenPwTwoAxisData<RealT, IdxT>>{},
              GENPWTWOAXIS_MANIFEST);
        visit(std::type_identity<Genqec<ScalarT, IdxT>>{},
              std::type_identity<GenqecData<RealT, IdxT>>{},
              GENQEC_MANIFEST);
        visit(std::type_identity<Genroe<ScalarT, IdxT>>{},
              std::type_identity<GenroeData<RealT, IdxT>>{},
              GENROE_MANIFEST);
        visit(std::type_identity<Gensae<ScalarT, IdxT>>{},
              std::type_identity<GensaeData<RealT, IdxT>>{},
              GENSAE_MANIFEST);
        visit(std::type_identity<Gentpf<ScalarT, IdxT>>{},
              std::type_identity<GentpfData<RealT, IdxT>>{},
              GENTPF_MANIFEST);
        visit(std::type_identity<Gentpj<ScalarT, IdxT>>{},
              std::type_identity<GentpjData<RealT, IdxT>>{},
              GENTPJ_MANIFEST);
        visit(std::type_identity<Gentra<ScalarT, IdxT>>{},
              std::type_identity<GentraData<RealT, IdxT>>{},
              GENTRA_MANIFEST);
        visit(std::type_identity<Controller::Reecb<ScalarT, IdxT>>{},
              std::type_identity<Controller::ReecbData<RealT, IdxT>>{},
              Controller::REECB_MANIFEST);
        visit(std::type_identity<Governor::Wtgta<ScalarT, IdxT>>{},
              std::type_identity<Governor::WtgtaData<RealT, IdxT>>{},
              Governor::WTGTA_MANIFEST);
        visit(std::type_identity<Controller::Wtgara<ScalarT, IdxT>>{},
              std::type_identity<Controller::WtgaraData<RealT, IdxT>>{},
              Controller::WTGARA_MANIFEST);
        visit(std::type_identity<Controller::Wtgtrqa<ScalarT, IdxT>>{},
              std::type_identity<Controller::WtgtrqaData<RealT, IdxT>>{},
              Controller::WTGTRQA_MANIFEST);
        visit(std::type_identity<Controller::Wtgpta<ScalarT, IdxT>>{},
              std::type_identity<Controller::WtgptaData<RealT, IdxT>>{},
              Controller::WTGPTA_MANIFEST);
        visit(std::type_identity<Controller::Wt2e1<ScalarT, IdxT>>{},
              std::type_identity<Controller::Wt2e1Data<RealT, IdxT>>{},
              Controller::WT2E1_MANIFEST);
        visit(std::type_identity<Governor::Wt12t1<ScalarT, IdxT>>{},
              std::type_identity<Governor::Wt12t1Data<RealT, IdxT>>{},
              Governor::WT12T1_MANIFEST);
        visit(std::type_identity<Controller::Wt12a1<ScalarT, IdxT>>{},
              std::type_identity<Controller::Wt12a1Data<RealT, IdxT>>{},
              Controller::WT12A1_MANIFEST);
        visit(std::type_identity<Controller::Wt3e1<ScalarT, IdxT>>{},
              std::type_identity<Controller::Wt3e1Data<RealT, IdxT>>{},
              Controller::WT3E1_MANIFEST);
        visit(std::type_identity<Governor::Wt3t1<ScalarT, IdxT>>{},
              std::type_identity<Governor::Wt3t1Data<RealT, IdxT>>{},
              Governor::WT3T1_MANIFEST);
        visit(std::type_identity<Controller::Wt3p1<ScalarT, IdxT>>{},
              std::type_identity<Controller::Wt3p1Data<RealT, IdxT>>{},
              Controller::WT3P1_MANIFEST);
        visit(std::type_identity<Controller::Pv1e<ScalarT, IdxT>>{},
              std::type_identity<Controller::Pv1eData<RealT, IdxT>>{},
              Controller::PV1E_MANIFEST);
        visit(std::type_identity<Controller::Reecc<ScalarT, IdxT>>{},
              std::type_identity<Controller::ReeccData<RealT, IdxT>>{},
              Controller::REECC_MANIFEST);
        visit(std::type_identity<Controller::Wt4e1<ScalarT, IdxT>>{},
              std::type_identity<Controller::Wt4e1Data<RealT, IdxT>>{},
              Controller::WT4E1_MANIFEST);
        visit(std::type_identity<Governor::Tgov1<ScalarT, IdxT>>{},
              std::type_identity<Governor::Tgov1Data<RealT, IdxT>>{},
              Governor::TGOV1_MANIFEST);
        visit(std::type_identity<Governor::GastPti<ScalarT, IdxT>>{},
              std::type_identity<Governor::GastPtiData<RealT, IdxT>>{},
              Governor::GASTPTI_MANIFEST);
        visit(std::type_identity<Governor::Hygov<ScalarT, IdxT>>{},
              std::type_identity<Governor::HygovData<RealT, IdxT>>{},
              Governor::HYGOV_MANIFEST);
        visit(std::type_identity<Governor::Gastge<ScalarT, IdxT>>{},
              std::type_identity<Governor::GastgeData<RealT, IdxT>>{},
              Governor::GASTGE_MANIFEST);
        visit(std::type_identity<Governor::Gpwscc<ScalarT, IdxT>>{},
              std::type_identity<Governor::GpwsccData<RealT, IdxT>>{},
              Governor::GPWSCC_MANIFEST);
        visit(std::type_identity<Governor::Hyg3<ScalarT, IdxT>>{},
              std::type_identity<Governor::Hyg3Data<RealT, IdxT>>{},
              Governor::HYG3_MANIFEST);
        visit(std::type_identity<Governor::Hygovr<ScalarT, IdxT>>{},
              std::type_identity<Governor::HygovrData<RealT, IdxT>>{},
              Governor::HYGOVR_MANIFEST);
        visit(std::type_identity<Governor::Ieeeg3<ScalarT, IdxT>>{},
              std::type_identity<Governor::Ieeeg3Data<RealT, IdxT>>{},
              Governor::IEEEG3_MANIFEST);
        visit(std::type_identity<Governor::Ieesgo<ScalarT, IdxT>>{},
              std::type_identity<Governor::IeesgoData<RealT, IdxT>>{},
              Governor::IEESGO_MANIFEST);
        visit(std::type_identity<Governor::Isogov1<ScalarT, IdxT>>{},
              std::type_identity<Governor::Isogov1Data<RealT, IdxT>>{},
              Governor::ISOGOV1_MANIFEST);
        visit(std::type_identity<Governor::Pidgov<ScalarT, IdxT>>{},
              std::type_identity<Governor::PidgovData<RealT, IdxT>>{},
              Governor::PIDGOV_MANIFEST);
        visit(std::type_identity<Governor::Turczt<ScalarT, IdxT>>{},
              std::type_identity<Governor::TurcztData<RealT, IdxT>>{},
              Governor::TURCZT_MANIFEST);
        visit(std::type_identity<Governor::Ucbgt<ScalarT, IdxT>>{},
              std::type_identity<Governor::UcbgtData<RealT, IdxT>>{},
              Governor::UCBGT_MANIFEST);
        visit(std::type_identity<Governor::Urgs3t<ScalarT, IdxT>>{},
              std::type_identity<Governor::Urgs3tData<RealT, IdxT>>{},
              Governor::URGS3T_MANIFEST);
        visit(std::type_identity<Governor::W2301<ScalarT, IdxT>>{},
              std::type_identity<Governor::W2301Data<RealT, IdxT>>{},
              Governor::W2301_MANIFEST);
        visit(std::type_identity<Governor::Wehgov<ScalarT, IdxT>>{},
              std::type_identity<Governor::WehgovData<RealT, IdxT>>{},
              Governor::WEHGOV_MANIFEST);
        visit(std::type_identity<Governor::Wpidhy<ScalarT, IdxT>>{},
              std::type_identity<Governor::WpidhyData<RealT, IdxT>>{},
              Governor::WPIDHY_MANIFEST);
        visit(std::type_identity<Governor::Wshydd<ScalarT, IdxT>>{},
              std::type_identity<Governor::WshyddData<RealT, IdxT>>{},
              Governor::WSHYDD_MANIFEST);
        visit(std::type_identity<Governor::Wsieg1<ScalarT, IdxT>>{},
              std::type_identity<Governor::Wsieg1Data<RealT, IdxT>>{},
              Governor::WSIEG1_MANIFEST);
        visit(std::type_identity<Stabilizer::Ieeest<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::IeeestData<RealT, IdxT>>{},
              Stabilizer::IEEEST_MANIFEST);
        visit(std::type_identity<Stabilizer::Iee2st<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::Iee2stData<RealT, IdxT>>{},
              Stabilizer::IEE2ST_MANIFEST);
        visit(std::type_identity<Controller::Maxex2<ScalarT, IdxT>>{},
              std::type_identity<Controller::Maxex2Data<RealT, IdxT>>{},
              Controller::MAXEX2_MANIFEST);
        visit(std::type_identity<Controller::Mnlex1<ScalarT, IdxT>>{},
              std::type_identity<Controller::Mnlex1Data<RealT, IdxT>>{},
              Controller::MNLEX1_MANIFEST);
        visit(std::type_identity<Controller::Oel3c<ScalarT, IdxT>>{},
              std::type_identity<Controller::Oel3cData<RealT, IdxT>>{},
              Controller::OEL3C_MANIFEST);
        visit(std::type_identity<Stabilizer::Pss2a<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::Pss2aData<RealT, IdxT>>{},
              Stabilizer::PSS2A_MANIFEST);
        visit(std::type_identity<Stabilizer::Pss3b<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::Pss3bData<RealT, IdxT>>{},
              Stabilizer::PSS3B_MANIFEST);
        visit(std::type_identity<Stabilizer::Pss4b<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::Pss4bData<RealT, IdxT>>{},
              Stabilizer::PSS4B_MANIFEST);
        visit(std::type_identity<Stabilizer::Pss5c<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::Pss5cData<RealT, IdxT>>{},
              Stabilizer::PSS5C_MANIFEST);
        visit(std::type_identity<Stabilizer::Psssh<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::PssshData<RealT, IdxT>>{},
              Stabilizer::PSSSH_MANIFEST);
        visit(std::type_identity<Stabilizer::St2cut<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::St2cutData<RealT, IdxT>>{},
              Stabilizer::ST2CUT_MANIFEST);
        visit(std::type_identity<Stabilizer::Stab2a<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::Stab2aData<RealT, IdxT>>{},
              Stabilizer::STAB2A_MANIFEST);
        visit(std::type_identity<Stabilizer::Stab4<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::Stab4Data<RealT, IdxT>>{},
              Stabilizer::STAB4_MANIFEST);
        visit(std::type_identity<Stabilizer::Stbsvc<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::StbsvcData<RealT, IdxT>>{},
              Stabilizer::STBSVC_MANIFEST);
        visit(std::type_identity<Controller::Uel1<ScalarT, IdxT>>{},
              std::type_identity<Controller::Uel1Data<RealT, IdxT>>{},
              Controller::UEL1_MANIFEST);
        visit(std::type_identity<Controller::Uel2<ScalarT, IdxT>>{},
              std::type_identity<Controller::Uel2Data<RealT, IdxT>>{},
              Controller::UEL2_MANIFEST);
        visit(std::type_identity<Exciter::Ieeet1<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Ieeet1Data<RealT, IdxT>>{},
              Exciter::IEEET1_MANIFEST);
        visit(std::type_identity<Exciter::Esdc1a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esdc1aData<RealT, IdxT>>{},
              Exciter::ESDC1A_MANIFEST);
        visit(std::type_identity<Exciter::Scrx<ScalarT, IdxT>>{},
              std::type_identity<Exciter::ScrxData<RealT, IdxT>>{},
              Exciter::SCRX_MANIFEST);
        visit(std::type_identity<Exciter::SexsPti<ScalarT, IdxT>>{},
              std::type_identity<Exciter::SexsPtiData<RealT, IdxT>>{},
              Exciter::SEXSPTI_MANIFEST);
        visit(std::type_identity<Exciter::Emac1t<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Emac1tData<RealT, IdxT>>{},
              Exciter::EMAC1T_MANIFEST);
        visit(std::type_identity<Exciter::Esac1a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esac1aData<RealT, IdxT>>{},
              Exciter::ESAC1A_MANIFEST);
        visit(std::type_identity<Exciter::Esac2a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esac2aData<RealT, IdxT>>{},
              Exciter::ESAC2A_MANIFEST);
        visit(std::type_identity<Exciter::Esac3a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esac3aData<RealT, IdxT>>{},
              Exciter::ESAC3A_MANIFEST);
        visit(std::type_identity<Exciter::Esac4a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esac4aData<RealT, IdxT>>{},
              Exciter::ESAC4A_MANIFEST);
        visit(std::type_identity<Exciter::Esac5a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esac5aData<RealT, IdxT>>{},
              Exciter::ESAC5A_MANIFEST);
        visit(std::type_identity<Exciter::Esac7b<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esac7bData<RealT, IdxT>>{},
              Exciter::ESAC7B_MANIFEST);
        visit(std::type_identity<Exciter::Esac8b<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esac8bData<RealT, IdxT>>{},
              Exciter::ESAC8B_MANIFEST);
        visit(std::type_identity<Exciter::Esdc3a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esdc3aData<RealT, IdxT>>{},
              Exciter::ESDC3A_MANIFEST);
        visit(std::type_identity<Exciter::Esdc4b<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esdc4bData<RealT, IdxT>>{},
              Exciter::ESDC4B_MANIFEST);
        visit(std::type_identity<Exciter::Esst1a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esst1aData<RealT, IdxT>>{},
              Exciter::ESST1A_MANIFEST);
        visit(std::type_identity<Exciter::Esst2a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esst2aData<RealT, IdxT>>{},
              Exciter::ESST2A_MANIFEST);
        visit(std::type_identity<Exciter::Esst3a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esst3aData<RealT, IdxT>>{},
              Exciter::ESST3A_MANIFEST);
        visit(std::type_identity<Exciter::Esst5b<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esst5bData<RealT, IdxT>>{},
              Exciter::ESST5B_MANIFEST);
        visit(std::type_identity<Exciter::Esst6b<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esst6bData<RealT, IdxT>>{},
              Exciter::ESST6B_MANIFEST);
        visit(std::type_identity<Exciter::Esst7b<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esst7bData<RealT, IdxT>>{},
              Exciter::ESST7B_MANIFEST);
        visit(std::type_identity<Exciter::Ex2000<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Ex2000Data<RealT, IdxT>>{},
              Exciter::EX2000_MANIFEST);
        visit(std::type_identity<Exciter::Exbas<ScalarT, IdxT>>{},
              std::type_identity<Exciter::ExbasData<RealT, IdxT>>{},
              Exciter::EXBAS_MANIFEST);
        visit(std::type_identity<Exciter::Exbbc<ScalarT, IdxT>>{},
              std::type_identity<Exciter::ExbbcData<RealT, IdxT>>{},
              Exciter::EXBBC_MANIFEST);
        visit(std::type_identity<Exciter::Exeli<ScalarT, IdxT>>{},
              std::type_identity<Exciter::ExeliData<RealT, IdxT>>{},
              Exciter::EXELI_MANIFEST);
        visit(std::type_identity<Exciter::Exst2<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Exst2Data<RealT, IdxT>>{},
              Exciter::EXST2_MANIFEST);
        visit(std::type_identity<Exciter::Exst3<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Exst3Data<RealT, IdxT>>{},
              Exciter::EXST3_MANIFEST);
        visit(std::type_identity<Exciter::Ieeet3<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Ieeet3Data<RealT, IdxT>>{},
              Exciter::IEEET3_MANIFEST);
        visit(std::type_identity<Exciter::Ivoex<ScalarT, IdxT>>{},
              std::type_identity<Exciter::IvoexData<RealT, IdxT>>{},
              Exciter::IVOEX_MANIFEST);
        visit(std::type_identity<Exciter::Rexs<ScalarT, IdxT>>{},
              std::type_identity<Exciter::RexsData<RealT, IdxT>>{},
              Exciter::REXS_MANIFEST);
        visit(std::type_identity<Exciter::Texs<ScalarT, IdxT>>{},
              std::type_identity<Exciter::TexsData<RealT, IdxT>>{},
              Exciter::TEXS_MANIFEST);
        visit(std::type_identity<Exciter::Urst5t<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Urst5tData<RealT, IdxT>>{},
              Exciter::URST5T_MANIFEST);
        visit(std::type_identity<Controller::Repca<ScalarT, IdxT>>{},
              std::type_identity<Controller::RepcaData<RealT, IdxT>>{},
              Controller::REPCA_MANIFEST);
        visit(std::type_identity<Controller::Lcfb1<ScalarT, IdxT>>{},
              std::type_identity<Controller::Lcfb1Data<RealT, IdxT>>{},
              Controller::LCFB1_MANIFEST);
        visit(std::type_identity<Controller::Var2<ScalarT, IdxT>>{},
              std::type_identity<Controller::Var2Data<RealT, IdxT>>{},
              Controller::VAR2_MANIFEST);
        visit(std::type_identity<ConstantSignalSource<ScalarT, IdxT>>{},
              std::type_identity<ConstantSignalSourceData<RealT, IdxT>>{},
              CONSTANT_SIGNAL_SOURCE_MANIFEST);
        visit(std::type_identity<FunctionSignalSource<ScalarT, IdxT>>{},
              std::type_identity<FunctionSignalSourceData<RealT, IdxT>>{},
              FUNCTION_SIGNAL_SOURCE_MANIFEST);
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
