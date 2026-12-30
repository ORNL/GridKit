#pragma once

#include <GridKit/Model/PhasorDynamics/DeviceLibrary.hpp>

namespace GridKit::PhasorDynamics
{
  // Only declarations are needed here. Each device supplies its own entry.
  template <typename, typename>
  class Bpainductionmotori;
  template <typename, typename>
  class Bpatypela;
  template <typename, typename>
  class Bpatypelb;
  template <typename, typename>
  class Branch;
  template <typename, typename>
  class Cim5;
  template <typename, typename>
  class Cim5ptr;
  template <typename, typename>
  class Cim6;
  template <typename, typename>
  class Cimtr2;
  template <typename, typename>
  class Cimw;
  template <typename, typename>
  class Cmld;
  template <typename, typename>
  class Cmpldw;
  template <typename, typename>
  class Cmpldwg;
  template <typename, typename>
  class Cmpldwnf;
  template <typename, typename>
  class ConstantSignalSource;
  template <typename, typename>
  class Dlight;
  template <typename, typename>
  class Extl;
  template <typename, typename>
  class FunctionSignalSource;
  template <typename, typename>
  class Gencc;
  template <typename, typename>
  class GenClassical;
  template <typename, typename>
  class GenPwFluxDecay;
  template <typename, typename>
  class GenPwTwoAxis;
  template <typename, typename>
  class Genqec;
  template <typename, typename>
  class Genqej;
  template <typename, typename>
  class Genroe;
  template <typename, typename>
  class Genrou;
  template <typename, typename>
  class Gensae;
  template <typename, typename>
  class Gensal;
  template <typename, typename>
  class Gentpf;
  template <typename, typename>
  class Gentpj;
  template <typename, typename>
  class Gentra;
  template <typename, typename>
  class Ieel;
  template <typename, typename>
  class Indmot1p;
  template <typename, typename>
  class Indmot1pptr;
  template <typename, typename>
  class Indmot3pa;
  template <typename, typename>
  class Ld1pac;
  template <typename, typename>
  class Ldelec;
  template <typename, typename>
  class Ldev1;
  template <typename, typename>
  class Ldfr;
  template <typename, typename>
  class Ldvfda;
  template <typename, typename>
  class LoadZ;
  template <typename, typename>
  class LoadZIP;
  template <typename, typename>
  class Motor1;
  template <typename, typename>
  class Motorc;
  template <typename, typename>
  class Motorcmp;
  template <typename, typename>
  class Motorw;
  template <typename, typename>
  class Motorx;
  template <typename, typename>
  class Perc1;
  template <typename, typename>
  class Perc2;
  template <typename, typename>
  class Scmov;
  template <typename, typename>
  class Wscc;

  namespace Controller
  {
    template <typename, typename>
    class Basoel2;
    template <typename, typename>
    class Ccomp4;
    template <typename, typename>
    class Ewtgfc;
    template <typename, typename>
    class Exwtg1;
    template <typename, typename>
    class Exwtge;
    template <typename, typename>
    class Lcfb1;
    template <typename, typename>
    class Lcfb1pti;
    template <typename, typename>
    class Maxex1;
    template <typename, typename>
    class Maxex2;
    template <typename, typename>
    class Mnlex1;
    template <typename, typename>
    class Mnlex2;
    template <typename, typename>
    class Mnlex3;
    template <typename, typename>
    class Oel1;
    template <typename, typename>
    class Oel1b;
    template <typename, typename>
    class Oel2c;
    template <typename, typename>
    class Oel3c;
    template <typename, typename>
    class Oel4c;
    template <typename, typename>
    class Oel5c;
    template <typename, typename>
    class Pauxss1a;
    template <typename, typename>
    class Pf1;
    template <typename, typename>
    class Pf2;
    template <typename, typename>
    class Pv1e;
    template <typename, typename>
    class Reeca;
    template <typename, typename>
    class Reecb;
    template <typename, typename>
    class Reecc;
    template <typename, typename>
    class Reecd;
    template <typename, typename>
    class Reece;
    template <typename, typename>
    class Repca;
    template <typename, typename>
    class Repcb;
    template <typename, typename>
    class Repcc;
    template <typename, typename>
    class Repcd;
    template <typename, typename>
    class Repce;
    template <typename, typename>
    class Repcgfmc1;
    template <typename, typename>
    class Scl1c;
    template <typename, typename>
    class Scl2c;
    template <typename, typename>
    class Uel1;
    template <typename, typename>
    class Uel2;
    template <typename, typename>
    class Uel2c;
    template <typename, typename>
    class Var1;
    template <typename, typename>
    class Var2;
    template <typename, typename>
    class Wt12a1;
    template <typename, typename>
    class Wt1pb;
    template <typename, typename>
    class Wt2e;
    template <typename, typename>
    class Wt2e1;
    template <typename, typename>
    class Wt2p;
    template <typename, typename>
    class Wt3e1;
    template <typename, typename>
    class Wt3p1;
    template <typename, typename>
    class Wt4e;
    template <typename, typename>
    class Wt4e1;
    template <typename, typename>
    class Wtgara;
    template <typename, typename>
    class Wtgibffra;
    template <typename, typename>
    class Wtgpta;
    template <typename, typename>
    class Wtgptb;
    template <typename, typename>
    class Wtgtrqa;
    template <typename, typename>
    class Wtgwgoa;
  } // namespace Controller

  namespace Converter
  {
    template <typename, typename>
    class Aspsh;
    template <typename, typename>
    class Cbest;
    template <typename, typename>
    class Cdc6;
    template <typename, typename>
    class Chsvct;
    template <typename, typename>
    class Chvdc2;
    template <typename, typename>
    class Cimtr1;
    template <typename, typename>
    class Cimtr3;
    template <typename, typename>
    class Cstatt;
    template <typename, typename>
    class Csvgn1;
    template <typename, typename>
    class Csvgn3;
    template <typename, typename>
    class Csvgn5;
    template <typename, typename>
    class Csvgn6;
    template <typename, typename>
    class Dera;
    template <typename, typename>
    class Dgpv;
    template <typename, typename>
    class Epcdc;
    template <typename, typename>
    class Genind;
    template <typename, typename>
    class Genwri;
    template <typename, typename>
    class Gewtg;
    template <typename, typename>
    class Msc1;
    template <typename, typename>
    class Msr1;
    template <typename, typename>
    class Pv1g;
    template <typename, typename>
    class Pvd1;
    template <typename, typename>
    class Regca;
    template <typename, typename>
    class Regcb;
    template <typename, typename>
    class Regcc;
    template <typename, typename>
    class Regfma1;
    template <typename, typename>
    class Regfmb1;
    template <typename, typename>
    class Regfmc1;
    template <typename, typename>
    class Stcon;
    template <typename, typename>
    class Svcwsc;
    template <typename, typename>
    class Svsmo1;
    template <typename, typename>
    class Svsmo2;
    template <typename, typename>
    class Svsmo3;
    template <typename, typename>
    class Svsmo4;
    template <typename, typename>
    class Vhvdc1;
    template <typename, typename>
    class Vhvdc2;
    template <typename, typename>
    class Vhvdc3;
    template <typename, typename>
    class Vhvdca1;
    template <typename, typename>
    class Vscdct;
    template <typename, typename>
    class Vwscc;
    template <typename, typename>
    class Wt1g;
    template <typename, typename>
    class Wt1g1;
    template <typename, typename>
    class Wt2g;
    template <typename, typename>
    class Wt2g1;
    template <typename, typename>
    class Wt3g;
    template <typename, typename>
    class Wt3g1;
    template <typename, typename>
    class Wt3g2;
    template <typename, typename>
    class Wt4g;
    template <typename, typename>
    class Wt4g1;
  } // namespace Converter

  namespace Exciter
  {
    template <typename, typename>
    class Ac10c;
    template <typename, typename>
    class Ac11c;
    template <typename, typename>
    class Ac1c;
    template <typename, typename>
    class Ac2c;
    template <typename, typename>
    class Ac3c;
    template <typename, typename>
    class Ac4c;
    template <typename, typename>
    class Ac5c;
    template <typename, typename>
    class Ac6c;
    template <typename, typename>
    class Ac7c;
    template <typename, typename>
    class Ac8b;
    template <typename, typename>
    class Ac8c;
    template <typename, typename>
    class Ac9c;
    template <typename, typename>
    class Bbsex1;
    template <typename, typename>
    class Bpaea;
    template <typename, typename>
    class Bpaeb;
    template <typename, typename>
    class Bpaec;
    template <typename, typename>
    class Bpaed;
    template <typename, typename>
    class Bpaef;
    template <typename, typename>
    class Bpaeg;
    template <typename, typename>
    class Bpaej;
    template <typename, typename>
    class Bpaek;
    template <typename, typename>
    class Bpafa;
    template <typename, typename>
    class Bpafb;
    template <typename, typename>
    class Bpafc;
    template <typename, typename>
    class Bpafd;
    template <typename, typename>
    class Bpafe;
    template <typename, typename>
    class Bpaff;
    template <typename, typename>
    class Bpafg;
    template <typename, typename>
    class Bpafh;
    template <typename, typename>
    class Bpafj;
    template <typename, typename>
    class Bpafk;
    template <typename, typename>
    class Bpafl;
    template <typename, typename>
    class Celin;
    template <typename, typename>
    class Dc1c;
    template <typename, typename>
    class Dc2c;
    template <typename, typename>
    class Dc4c;
    template <typename, typename>
    class Emac1t;
    template <typename, typename>
    class Esac1a;
    template <typename, typename>
    class Esac2a;
    template <typename, typename>
    class Esac3a;
    template <typename, typename>
    class Esac4a;
    template <typename, typename>
    class Esac5a;
    template <typename, typename>
    class Esac6a;
    template <typename, typename>
    class Esac7b;
    template <typename, typename>
    class Esac8b;
    template <typename, typename>
    class Esac8bge;
    template <typename, typename>
    class Esdc1a;
    template <typename, typename>
    class Esdc2a;
    template <typename, typename>
    class Esdc3a;
    template <typename, typename>
    class Esdc4b;
    template <typename, typename>
    class Esst1a;
    template <typename, typename>
    class Esst2a;
    template <typename, typename>
    class Esst3a;
    template <typename, typename>
    class Esst4b;
    template <typename, typename>
    class Esst5b;
    template <typename, typename>
    class Esst6b;
    template <typename, typename>
    class Esst7b;
    template <typename, typename>
    class Esurry;
    template <typename, typename>
    class Ex2000;
    template <typename, typename>
    class Exac1;
    template <typename, typename>
    class Exac1a;
    template <typename, typename>
    class Exac1m;
    template <typename, typename>
    class Exac2;
    template <typename, typename>
    class Exac3;
    template <typename, typename>
    class Exac3a;
    template <typename, typename>
    class Exac4;
    template <typename, typename>
    class Exac6a;
    template <typename, typename>
    class Exac8b;
    template <typename, typename>
    class Exbas;
    template <typename, typename>
    class Exbbc;
    template <typename, typename>
    class Exdc1;
    template <typename, typename>
    class Exdc2a;
    template <typename, typename>
    class Exdc2ge;
    template <typename, typename>
    class Exdc2pti;
    template <typename, typename>
    class Exdc4;
    template <typename, typename>
    class Exeli;
    template <typename, typename>
    class Exivo;
    template <typename, typename>
    class Expic1;
    template <typename, typename>
    class Exst1ge;
    template <typename, typename>
    class Exst1pti;
    template <typename, typename>
    class Exst2;
    template <typename, typename>
    class Exst2a;
    template <typename, typename>
    class Exst3;
    template <typename, typename>
    class Exst3a;
    template <typename, typename>
    class Exst4b;
    template <typename, typename>
    class Ieeet1;
    template <typename, typename>
    class Ieeet2;
    template <typename, typename>
    class Ieeet3;
    template <typename, typename>
    class Ieeet4;
    template <typename, typename>
    class Ieeet5;
    template <typename, typename>
    class Ieeex1;
    template <typename, typename>
    class Ieeex2;
    template <typename, typename>
    class Ieeex3;
    template <typename, typename>
    class Ieeex4;
    template <typename, typename>
    class Ieet1a;
    template <typename, typename>
    class Ieet1b;
    template <typename, typename>
    class Ieet5a;
    template <typename, typename>
    class Ieex2a;
    template <typename, typename>
    class Ivoex;
    template <typename, typename>
    class Mexs;
    template <typename, typename>
    class Rexs;
    template <typename, typename>
    class Rexsy1;
    template <typename, typename>
    class Rexsys;
    template <typename, typename>
    class Scrx;
    template <typename, typename>
    class SexsPti;
    template <typename, typename>
    class Sexsge;
    template <typename, typename>
    class St10c;
    template <typename, typename>
    class St1c;
    template <typename, typename>
    class St2c;
    template <typename, typename>
    class St3c;
    template <typename, typename>
    class St4c;
    template <typename, typename>
    class St5c;
    template <typename, typename>
    class St6c;
    template <typename, typename>
    class St6cpti;
    template <typename, typename>
    class St7c;
    template <typename, typename>
    class St8c;
    template <typename, typename>
    class St9c;
    template <typename, typename>
    class Texs;
    template <typename, typename>
    class Urst5t;
  } // namespace Exciter

  namespace Governor
  {
    template <typename, typename>
    class Bbgov1;
    template <typename, typename>
    class Bpagg;
    template <typename, typename>
    class Bpagh;
    template <typename, typename>
    class Bpagsta;
    template <typename, typename>
    class Bpagstb;
    template <typename, typename>
    class Bpagstc;
    template <typename, typename>
    class Bpagwtw;
    template <typename, typename>
    class Ccbt1;
    template <typename, typename>
    class Crcmgv;
    template <typename, typename>
    class Degov;
    template <typename, typename>
    class Degov1;
    template <typename, typename>
    class G2wscc;
    template <typename, typename>
    class Gast2a;
    template <typename, typename>
    class Gast2aair;
    template <typename, typename>
    class GastPti;
    template <typename, typename>
    class Gastd;
    template <typename, typename>
    class Gastge;
    template <typename, typename>
    class Gastwd;
    template <typename, typename>
    class Gastwdair;
    template <typename, typename>
    class Ggov1;
    template <typename, typename>
    class Ggov2;
    template <typename, typename>
    class Ggov3;
    template <typename, typename>
    class Gpwscc;
    template <typename, typename>
    class H6b;
    template <typename, typename>
    class H6e;
    template <typename, typename>
    class Hrsgsimple;
    template <typename, typename>
    class Hyg3;
    template <typename, typename>
    class Hygov;
    template <typename, typename>
    class Hygov2;
    template <typename, typename>
    class Hygov4;
    template <typename, typename>
    class Hygovd;
    template <typename, typename>
    class Hygovr;
    template <typename, typename>
    class Ieeeg1;
    template <typename, typename>
    class Ieeeg1pid;
    template <typename, typename>
    class Ieeeg2;
    template <typename, typename>
    class Ieeeg3;
    template <typename, typename>
    class Ieeeg3d;
    template <typename, typename>
    class Ieeeg3ge;
    template <typename, typename>
    class Ieesgo;
    template <typename, typename>
    class Ieesgod;
    template <typename, typename>
    class Isogov1;
    template <typename, typename>
    class Pidgov;
    template <typename, typename>
    class Pidgovd;
    template <typename, typename>
    class Tgov1;
    template <typename, typename>
    class Tgov1d;
    template <typename, typename>
    class Tgov2;
    template <typename, typename>
    class Tgov3;
    template <typename, typename>
    class Tgov5;
    template <typename, typename>
    class Tpsh;
    template <typename, typename>
    class Turczt;
    template <typename, typename>
    class Ucbgt;
    template <typename, typename>
    class Uccpss;
    template <typename, typename>
    class Uhrsg;
    template <typename, typename>
    class Urgs3t;
    template <typename, typename>
    class W2301;
    template <typename, typename>
    class Wehgov;
    template <typename, typename>
    class Wesgov;
    template <typename, typename>
    class Wndtge;
    template <typename, typename>
    class Wndtrb;
    template <typename, typename>
    class Wpidhy;
    template <typename, typename>
    class Wpidhyd;
    template <typename, typename>
    class Wshydd;
    template <typename, typename>
    class Wshygp;
    template <typename, typename>
    class Wsieg1;
    template <typename, typename>
    class Wt12t1;
    template <typename, typename>
    class Wt1t;
    template <typename, typename>
    class Wt3t;
    template <typename, typename>
    class Wt3t1;
    template <typename, typename>
    class Wt4t;
    template <typename, typename>
    class Wtdta1;
    template <typename, typename>
    class Wtgta;
    template <typename, typename>
    class Wtgtb;
  } // namespace Governor

  namespace Measurement
  {
    template <typename, typename>
    class FrequencySensor;
  } // namespace Measurement

  namespace Relay
  {
    template <typename, typename>
    class Distrelay;
    template <typename, typename>
    class Gp1;
    template <typename, typename>
    class Gp2;
    template <typename, typename>
    class Gp3;
    template <typename, typename>
    class Lhfrt;
    template <typename, typename>
    class Lhvrt;
    template <typename, typename>
    class Locti;
    template <typename, typename>
    class Lsdt1;
    template <typename, typename>
    class Lsdt2;
    template <typename, typename>
    class Lsdt9;
    template <typename, typename>
    class Ooslen;
    template <typename, typename>
    class Tiocrs;
    template <typename, typename>
    class Tlin1;
  } // namespace Relay

  namespace Stabilizer
  {
    template <typename, typename>
    class Bpasf;
    template <typename, typename>
    class Iee2st;
    template <typename, typename>
    class Ieeest;
    template <typename, typename>
    class Ivost;
    template <typename, typename>
    class Pfqrg;
    template <typename, typename>
    class Pss1a;
    template <typename, typename>
    class Pss2a;
    template <typename, typename>
    class Pss2b;
    template <typename, typename>
    class Pss2c;
    template <typename, typename>
    class Pss3b;
    template <typename, typename>
    class Pss3c;
    template <typename, typename>
    class Pss4b;
    template <typename, typename>
    class Pss4c;
    template <typename, typename>
    class Pss5c;
    template <typename, typename>
    class Pss6c;
    template <typename, typename>
    class Pss7c;
    template <typename, typename>
    class Psssb;
    template <typename, typename>
    class Psssh;
    template <typename, typename>
    class Ptist1;
    template <typename, typename>
    class Ptist3;
    template <typename, typename>
    class St2cut;
    template <typename, typename>
    class Stab1;
    template <typename, typename>
    class Stab2a;
    template <typename, typename>
    class Stab3;
    template <typename, typename>
    class Stab4;
    template <typename, typename>
    class Stbsvc;
    template <typename, typename>
    class Wsccst;
  } // namespace Stabilizer

  template <typename ScalarT, typename IdxT>
  std::span<const DeviceEntry<ScalarT, IdxT>> deviceLibrary()
  {
    static const DeviceEntry<ScalarT, IdxT> entries[] = {
        deviceEntry<Converter::Regca, ScalarT, IdxT>(),
        deviceEntry<Converter::Aspsh, ScalarT, IdxT>(),
        deviceEntry<Converter::Cbest, ScalarT, IdxT>(),
        deviceEntry<Converter::Cdc6, ScalarT, IdxT>(),
        deviceEntry<Converter::Chsvct, ScalarT, IdxT>(),
        deviceEntry<Converter::Chvdc2, ScalarT, IdxT>(),
        deviceEntry<Converter::Cimtr1, ScalarT, IdxT>(),
        deviceEntry<Converter::Cimtr3, ScalarT, IdxT>(),
        deviceEntry<Converter::Cstatt, ScalarT, IdxT>(),
        deviceEntry<Converter::Csvgn1, ScalarT, IdxT>(),
        deviceEntry<Converter::Csvgn3, ScalarT, IdxT>(),
        deviceEntry<Converter::Csvgn5, ScalarT, IdxT>(),
        deviceEntry<Converter::Csvgn6, ScalarT, IdxT>(),
        deviceEntry<Converter::Dera, ScalarT, IdxT>(),
        deviceEntry<Converter::Dgpv, ScalarT, IdxT>(),
        deviceEntry<Converter::Epcdc, ScalarT, IdxT>(),
        deviceEntry<Converter::Genind, ScalarT, IdxT>(),
        deviceEntry<Converter::Genwri, ScalarT, IdxT>(),
        deviceEntry<Converter::Gewtg, ScalarT, IdxT>(),
        deviceEntry<Converter::Msc1, ScalarT, IdxT>(),
        deviceEntry<Converter::Msr1, ScalarT, IdxT>(),
        deviceEntry<Converter::Pv1g, ScalarT, IdxT>(),
        deviceEntry<Converter::Pvd1, ScalarT, IdxT>(),
        deviceEntry<Converter::Regcb, ScalarT, IdxT>(),
        deviceEntry<Converter::Regcc, ScalarT, IdxT>(),
        deviceEntry<Converter::Regfma1, ScalarT, IdxT>(),
        deviceEntry<Converter::Regfmb1, ScalarT, IdxT>(),
        deviceEntry<Converter::Regfmc1, ScalarT, IdxT>(),
        deviceEntry<Converter::Stcon, ScalarT, IdxT>(),
        deviceEntry<Converter::Svcwsc, ScalarT, IdxT>(),
        deviceEntry<Converter::Svsmo1, ScalarT, IdxT>(),
        deviceEntry<Converter::Svsmo2, ScalarT, IdxT>(),
        deviceEntry<Converter::Svsmo3, ScalarT, IdxT>(),
        deviceEntry<Converter::Svsmo4, ScalarT, IdxT>(),
        deviceEntry<Converter::Vhvdc1, ScalarT, IdxT>(),
        deviceEntry<Converter::Vhvdc2, ScalarT, IdxT>(),
        deviceEntry<Converter::Vhvdc3, ScalarT, IdxT>(),
        deviceEntry<Converter::Vhvdca1, ScalarT, IdxT>(),
        deviceEntry<Converter::Vscdct, ScalarT, IdxT>(),
        deviceEntry<Converter::Vwscc, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt1g, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt1g1, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt2g, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt2g1, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt3g, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt3g1, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt3g2, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt4g, ScalarT, IdxT>(),
        deviceEntry<Converter::Wt4g1, ScalarT, IdxT>(),
        deviceEntry<Branch, ScalarT, IdxT>(),
        deviceEntry<Scmov, ScalarT, IdxT>(),
        deviceEntry<LoadZ, ScalarT, IdxT>(),
        deviceEntry<LoadZIP, ScalarT, IdxT>(),
        deviceEntry<Bpainductionmotori, ScalarT, IdxT>(),
        deviceEntry<Bpatypela, ScalarT, IdxT>(),
        deviceEntry<Bpatypelb, ScalarT, IdxT>(),
        deviceEntry<Cim5, ScalarT, IdxT>(),
        deviceEntry<Cim5ptr, ScalarT, IdxT>(),
        deviceEntry<Cim6, ScalarT, IdxT>(),
        deviceEntry<Cimtr2, ScalarT, IdxT>(),
        deviceEntry<Cimw, ScalarT, IdxT>(),
        deviceEntry<Cmld, ScalarT, IdxT>(),
        deviceEntry<Cmpldw, ScalarT, IdxT>(),
        deviceEntry<Cmpldwg, ScalarT, IdxT>(),
        deviceEntry<Cmpldwnf, ScalarT, IdxT>(),
        deviceEntry<Dlight, ScalarT, IdxT>(),
        deviceEntry<Extl, ScalarT, IdxT>(),
        deviceEntry<Ieel, ScalarT, IdxT>(),
        deviceEntry<Indmot1p, ScalarT, IdxT>(),
        deviceEntry<Indmot1pptr, ScalarT, IdxT>(),
        deviceEntry<Indmot3pa, ScalarT, IdxT>(),
        deviceEntry<Ld1pac, ScalarT, IdxT>(),
        deviceEntry<Ldelec, ScalarT, IdxT>(),
        deviceEntry<Ldev1, ScalarT, IdxT>(),
        deviceEntry<Ldfr, ScalarT, IdxT>(),
        deviceEntry<Ldvfda, ScalarT, IdxT>(),
        deviceEntry<Motor1, ScalarT, IdxT>(),
        deviceEntry<Motorc, ScalarT, IdxT>(),
        deviceEntry<Motorcmp, ScalarT, IdxT>(),
        deviceEntry<Motorw, ScalarT, IdxT>(),
        deviceEntry<Motorx, ScalarT, IdxT>(),
        deviceEntry<Perc1, ScalarT, IdxT>(),
        deviceEntry<Perc2, ScalarT, IdxT>(),
        deviceEntry<Wscc, ScalarT, IdxT>(),
        deviceEntry<Genrou, ScalarT, IdxT>(),
        deviceEntry<Gensal, ScalarT, IdxT>(),
        deviceEntry<GenClassical, ScalarT, IdxT>(),
        deviceEntry<Gencc, ScalarT, IdxT>(),
        deviceEntry<GenPwFluxDecay, ScalarT, IdxT>(),
        deviceEntry<GenPwTwoAxis, ScalarT, IdxT>(),
        deviceEntry<Genqec, ScalarT, IdxT>(),
        deviceEntry<Genqej, ScalarT, IdxT>(),
        deviceEntry<Genroe, ScalarT, IdxT>(),
        deviceEntry<Gensae, ScalarT, IdxT>(),
        deviceEntry<Gentpf, ScalarT, IdxT>(),
        deviceEntry<Gentpj, ScalarT, IdxT>(),
        deviceEntry<Gentra, ScalarT, IdxT>(),
        deviceEntry<Controller::Ccomp4, ScalarT, IdxT>(),
        deviceEntry<Controller::Reecb, ScalarT, IdxT>(),
        deviceEntry<Controller::Repce, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt1pb, ScalarT, IdxT>(),
        deviceEntry<Controller::Wtgara, ScalarT, IdxT>(),
        deviceEntry<Controller::Wtgibffra, ScalarT, IdxT>(),
        deviceEntry<Controller::Wtgtrqa, ScalarT, IdxT>(),
        deviceEntry<Controller::Wtgpta, ScalarT, IdxT>(),
        deviceEntry<Controller::Wtgptb, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt2e, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt2e1, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt2p, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt12a1, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt3e1, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt4e, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt4e1, ScalarT, IdxT>(),
        deviceEntry<Controller::Exwtg1, ScalarT, IdxT>(),
        deviceEntry<Controller::Exwtge, ScalarT, IdxT>(),
        deviceEntry<Controller::Ewtgfc, ScalarT, IdxT>(),
        deviceEntry<Controller::Wt3p1, ScalarT, IdxT>(),
        deviceEntry<Controller::Pv1e, ScalarT, IdxT>(),
        deviceEntry<Controller::Reeca, ScalarT, IdxT>(),
        deviceEntry<Controller::Reecc, ScalarT, IdxT>(),
        deviceEntry<Controller::Reecd, ScalarT, IdxT>(),
        deviceEntry<Controller::Reece, ScalarT, IdxT>(),
        deviceEntry<Controller::Basoel2, ScalarT, IdxT>(),
        deviceEntry<Controller::Maxex1, ScalarT, IdxT>(),
        deviceEntry<Controller::Maxex2, ScalarT, IdxT>(),
        deviceEntry<Controller::Mnlex1, ScalarT, IdxT>(),
        deviceEntry<Controller::Mnlex2, ScalarT, IdxT>(),
        deviceEntry<Controller::Mnlex3, ScalarT, IdxT>(),
        deviceEntry<Controller::Oel1, ScalarT, IdxT>(),
        deviceEntry<Controller::Oel1b, ScalarT, IdxT>(),
        deviceEntry<Controller::Oel2c, ScalarT, IdxT>(),
        deviceEntry<Controller::Oel3c, ScalarT, IdxT>(),
        deviceEntry<Controller::Oel4c, ScalarT, IdxT>(),
        deviceEntry<Controller::Oel5c, ScalarT, IdxT>(),
        deviceEntry<Controller::Scl1c, ScalarT, IdxT>(),
        deviceEntry<Controller::Scl2c, ScalarT, IdxT>(),
        deviceEntry<Controller::Uel1, ScalarT, IdxT>(),
        deviceEntry<Controller::Uel2, ScalarT, IdxT>(),
        deviceEntry<Controller::Uel2c, ScalarT, IdxT>(),
        deviceEntry<Controller::Wtgwgoa, ScalarT, IdxT>(),
        deviceEntry<Controller::Lcfb1, ScalarT, IdxT>(),
        deviceEntry<Controller::Lcfb1pti, ScalarT, IdxT>(),
        deviceEntry<Controller::Pauxss1a, ScalarT, IdxT>(),
        deviceEntry<Controller::Pf1, ScalarT, IdxT>(),
        deviceEntry<Controller::Pf2, ScalarT, IdxT>(),
        deviceEntry<Controller::Repcb, ScalarT, IdxT>(),
        deviceEntry<Controller::Repcc, ScalarT, IdxT>(),
        deviceEntry<Controller::Repcd, ScalarT, IdxT>(),
        deviceEntry<Controller::Repcgfmc1, ScalarT, IdxT>(),
        deviceEntry<Controller::Var1, ScalarT, IdxT>(),
        deviceEntry<Controller::Var2, ScalarT, IdxT>(),
        deviceEntry<Governor::Ieeeg3d, ScalarT, IdxT>(),
        deviceEntry<Governor::Pidgovd, ScalarT, IdxT>(),
        deviceEntry<Governor::Tgov1, ScalarT, IdxT>(),
        deviceEntry<Governor::GastPti, ScalarT, IdxT>(),
        deviceEntry<Governor::Hygov, ScalarT, IdxT>(),
        deviceEntry<Governor::Tpsh, ScalarT, IdxT>(),
        deviceEntry<Governor::Wpidhyd, ScalarT, IdxT>(),
        deviceEntry<Governor::Wtdta1, ScalarT, IdxT>(),
        deviceEntry<Governor::Wtgta, ScalarT, IdxT>(),
        deviceEntry<Governor::Wtgtb, ScalarT, IdxT>(),
        deviceEntry<Governor::Wt1t, ScalarT, IdxT>(),
        deviceEntry<Governor::Wt12t1, ScalarT, IdxT>(),
        deviceEntry<Governor::Wndtge, ScalarT, IdxT>(),
        deviceEntry<Governor::Wndtrb, ScalarT, IdxT>(),
        deviceEntry<Governor::Wt3t, ScalarT, IdxT>(),
        deviceEntry<Governor::Wt3t1, ScalarT, IdxT>(),
        deviceEntry<Governor::Wt4t, ScalarT, IdxT>(),
        deviceEntry<Governor::Bbgov1, ScalarT, IdxT>(),
        deviceEntry<Governor::Bpagg, ScalarT, IdxT>(),
        deviceEntry<Governor::Bpagh, ScalarT, IdxT>(),
        deviceEntry<Governor::Bpagsta, ScalarT, IdxT>(),
        deviceEntry<Governor::Bpagstb, ScalarT, IdxT>(),
        deviceEntry<Governor::Bpagstc, ScalarT, IdxT>(),
        deviceEntry<Governor::Bpagwtw, ScalarT, IdxT>(),
        deviceEntry<Governor::Ccbt1, ScalarT, IdxT>(),
        deviceEntry<Governor::Crcmgv, ScalarT, IdxT>(),
        deviceEntry<Governor::Degov, ScalarT, IdxT>(),
        deviceEntry<Governor::Degov1, ScalarT, IdxT>(),
        deviceEntry<Governor::G2wscc, ScalarT, IdxT>(),
        deviceEntry<Governor::Gast2a, ScalarT, IdxT>(),
        deviceEntry<Governor::Gast2aair, ScalarT, IdxT>(),
        deviceEntry<Governor::Gastd, ScalarT, IdxT>(),
        deviceEntry<Governor::Gastge, ScalarT, IdxT>(),
        deviceEntry<Governor::Gastwd, ScalarT, IdxT>(),
        deviceEntry<Governor::Gastwdair, ScalarT, IdxT>(),
        deviceEntry<Governor::Ggov1, ScalarT, IdxT>(),
        deviceEntry<Governor::Ggov2, ScalarT, IdxT>(),
        deviceEntry<Governor::Ggov3, ScalarT, IdxT>(),
        deviceEntry<Governor::Gpwscc, ScalarT, IdxT>(),
        deviceEntry<Governor::H6b, ScalarT, IdxT>(),
        deviceEntry<Governor::H6e, ScalarT, IdxT>(),
        deviceEntry<Governor::Hrsgsimple, ScalarT, IdxT>(),
        deviceEntry<Governor::Hyg3, ScalarT, IdxT>(),
        deviceEntry<Governor::Hygov2, ScalarT, IdxT>(),
        deviceEntry<Governor::Hygov4, ScalarT, IdxT>(),
        deviceEntry<Governor::Hygovd, ScalarT, IdxT>(),
        deviceEntry<Governor::Hygovr, ScalarT, IdxT>(),
        deviceEntry<Governor::Ieeeg1, ScalarT, IdxT>(),
        deviceEntry<Governor::Ieeeg1pid, ScalarT, IdxT>(),
        deviceEntry<Governor::Ieeeg2, ScalarT, IdxT>(),
        deviceEntry<Governor::Ieeeg3, ScalarT, IdxT>(),
        deviceEntry<Governor::Ieeeg3ge, ScalarT, IdxT>(),
        deviceEntry<Governor::Ieesgo, ScalarT, IdxT>(),
        deviceEntry<Governor::Ieesgod, ScalarT, IdxT>(),
        deviceEntry<Governor::Isogov1, ScalarT, IdxT>(),
        deviceEntry<Governor::Pidgov, ScalarT, IdxT>(),
        deviceEntry<Governor::Tgov1d, ScalarT, IdxT>(),
        deviceEntry<Governor::Tgov2, ScalarT, IdxT>(),
        deviceEntry<Governor::Tgov3, ScalarT, IdxT>(),
        deviceEntry<Governor::Tgov5, ScalarT, IdxT>(),
        deviceEntry<Governor::Turczt, ScalarT, IdxT>(),
        deviceEntry<Governor::Ucbgt, ScalarT, IdxT>(),
        deviceEntry<Governor::Uccpss, ScalarT, IdxT>(),
        deviceEntry<Governor::Uhrsg, ScalarT, IdxT>(),
        deviceEntry<Governor::Urgs3t, ScalarT, IdxT>(),
        deviceEntry<Governor::W2301, ScalarT, IdxT>(),
        deviceEntry<Governor::Wehgov, ScalarT, IdxT>(),
        deviceEntry<Governor::Wesgov, ScalarT, IdxT>(),
        deviceEntry<Governor::Wpidhy, ScalarT, IdxT>(),
        deviceEntry<Governor::Wshydd, ScalarT, IdxT>(),
        deviceEntry<Governor::Wshygp, ScalarT, IdxT>(),
        deviceEntry<Governor::Wsieg1, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Ieeest, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Bpasf, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Iee2st, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Ivost, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pfqrg, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss1a, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss2a, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss2b, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss2c, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss3b, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss3c, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss4b, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss4c, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss5c, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss6c, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Pss7c, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Psssb, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Psssh, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Ptist1, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Ptist3, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::St2cut, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Stab1, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Stab2a, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Stab3, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Stab4, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Stbsvc, ScalarT, IdxT>(),
        deviceEntry<Stabilizer::Wsccst, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeet1, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esdc1a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Scrx, ScalarT, IdxT>(),
        deviceEntry<Exciter::SexsPti, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac10c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac11c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac1c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac2c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac3c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac4c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac5c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac6c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac7c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac8b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac8c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ac9c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bbsex1, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaea, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaeb, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaec, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaed, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaef, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaeg, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaej, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaek, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafa, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafb, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafc, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafd, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafe, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpaff, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafg, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafh, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafj, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafk, ScalarT, IdxT>(),
        deviceEntry<Exciter::Bpafl, ScalarT, IdxT>(),
        deviceEntry<Exciter::Celin, ScalarT, IdxT>(),
        deviceEntry<Exciter::Dc1c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Dc2c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Dc4c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Emac1t, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac1a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac2a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac3a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac4a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac5a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac6a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac7b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac8b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esac8bge, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esdc2a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esdc3a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esdc4b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esst1a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esst2a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esst3a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esst4b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esst5b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esst6b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esst7b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Esurry, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ex2000, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac1, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac1a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac1m, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac2, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac3, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac3a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac4, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac6a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exac8b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exbas, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exbbc, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exdc1, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exdc2a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exdc2ge, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exdc2pti, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exdc4, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exeli, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exivo, ScalarT, IdxT>(),
        deviceEntry<Exciter::Expic1, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exst1ge, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exst1pti, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exst2, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exst2a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exst3, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exst3a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Exst4b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeet2, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeet3, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeet4, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeet5, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeex1, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeex2, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeex3, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieeex4, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieet1a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieet1b, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieet5a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ieex2a, ScalarT, IdxT>(),
        deviceEntry<Exciter::Ivoex, ScalarT, IdxT>(),
        deviceEntry<Exciter::Mexs, ScalarT, IdxT>(),
        deviceEntry<Exciter::Rexs, ScalarT, IdxT>(),
        deviceEntry<Exciter::Rexsy1, ScalarT, IdxT>(),
        deviceEntry<Exciter::Rexsys, ScalarT, IdxT>(),
        deviceEntry<Exciter::Sexsge, ScalarT, IdxT>(),
        deviceEntry<Exciter::St10c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St1c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St2c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St3c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St4c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St5c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St6c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St6cpti, ScalarT, IdxT>(),
        deviceEntry<Exciter::St7c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St8c, ScalarT, IdxT>(),
        deviceEntry<Exciter::St9c, ScalarT, IdxT>(),
        deviceEntry<Exciter::Texs, ScalarT, IdxT>(),
        deviceEntry<Exciter::Urst5t, ScalarT, IdxT>(),
        deviceEntry<Controller::Repca, ScalarT, IdxT>(),
        deviceEntry<Measurement::FrequencySensor, ScalarT, IdxT>(),
        deviceEntry<Relay::Distrelay, ScalarT, IdxT>(),
        deviceEntry<Relay::Gp1, ScalarT, IdxT>(),
        deviceEntry<Relay::Gp2, ScalarT, IdxT>(),
        deviceEntry<Relay::Gp3, ScalarT, IdxT>(),
        deviceEntry<Relay::Lhfrt, ScalarT, IdxT>(),
        deviceEntry<Relay::Lhvrt, ScalarT, IdxT>(),
        deviceEntry<Relay::Locti, ScalarT, IdxT>(),
        deviceEntry<Relay::Lsdt1, ScalarT, IdxT>(),
        deviceEntry<Relay::Lsdt2, ScalarT, IdxT>(),
        deviceEntry<Relay::Lsdt9, ScalarT, IdxT>(),
        deviceEntry<Relay::Ooslen, ScalarT, IdxT>(),
        deviceEntry<Relay::Tiocrs, ScalarT, IdxT>(),
        deviceEntry<Relay::Tlin1, ScalarT, IdxT>(),
        deviceEntry<ConstantSignalSource, ScalarT, IdxT>(),
        deviceEntry<FunctionSignalSource, ScalarT, IdxT>(),
    };
    return entries;
  }
} // namespace GridKit::PhasorDynamics
