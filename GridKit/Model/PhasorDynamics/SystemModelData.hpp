#pragma once

#include <filesystem>
#include <istream>
#include <optional>
#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Controller/BASOEL2/Basoel2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EWTGFC/EwtgfcData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTG1/Exwtg1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTGE/ExwtgeData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1/Lcfb1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1PTI/Lcfb1ptiData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX1/Maxex1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX1/Mnlex1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX2/Mnlex2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX3/Mnlex3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1/Oel1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1B/Oel1bData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL2C/Oel2cData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL3C/Oel3cData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL4C/Oel4cData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL5C/Oel5cData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PAUXSS1A/Pauxss1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PF1/Pf1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PF2/Pf2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PV1E/Pv1eData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECA/ReecaData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECC/ReeccData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECD/ReecdData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/ReeceData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCB/RepcbData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCC/RepccData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCD/RepcdData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCGFMC1/Repcgfmc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL1C/Scl1cData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL2C/Scl2cData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL1/Uel1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2/Uel2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2C/Uel2cData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR1/Var1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR2/Var2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT12A1/Wt12a1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2E/Wt2eData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2E1/Wt2e1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2P/Wt2pData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3E1/Wt3e1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3P1/Wt3p1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E/Wt4eData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E1/Wt4e1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGARA/WtgaraData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTA/WtgptaData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTB/WtgptbData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/WtgtrqaData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGWGOA/WtgwgoaData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CBEST/CbestData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHSVCT/ChsvctData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CIMTR1/Cimtr1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CIMTR3/Cimtr3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSTATT/CstattData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN1/Csvgn1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN3/Csvgn3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN5/Csvgn5Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN6/Csvgn6Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DERA/DeraData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DGPV/DgpvData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENIND/GenindData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENWRI/GenwriData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GEWTG/GewtgData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PV1G/Pv1gData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PVD1/Pvd1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/RegcbData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCC/RegccData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMB1/Regfmb1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMC1/Regfmc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/STCON/StconData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/SvcwscData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO1/Svsmo1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO3/Svsmo3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDC1/Vhvdc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDC2/Vhvdc2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VSCDCT/VscdctData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VWSCC/VwsccData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT1G/Wt1gData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT1G1/Wt1g1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G/Wt2gData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G1/Wt2g1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G/Wt3gData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G1/Wt3g1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G2/Wt3g2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT4G/Wt4gData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT4G1/Wt4g1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC10C/Ac10cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC11C/Ac11cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC1C/Ac1cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC2C/Ac2cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC3C/Ac3cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC4C/Ac4cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC5C/Ac5cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC6C/Ac6cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC7C/Ac7cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC8B/Ac8bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC8C/Ac8cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC9C/Ac9cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BBSEX1/Bbsex1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEA/BpaeaData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEB/BpaebData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEC/BpaecData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAED/BpaedData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEF/BpaefData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEG/BpaegData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEJ/BpaejData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEK/BpaekData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFA/BpafaData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFB/BpafbData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFC/BpafcData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFD/BpafdData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFE/BpafeData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFF/BpaffData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFG/BpafgData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFH/BpafhData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFJ/BpafjData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFK/BpafkData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFL/BpaflData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/CELIN/CelinData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC1C/Dc1cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC2C/Dc2cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC4C/Dc4cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EMAC1T/Emac1tData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC1A/Esac1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC2A/Esac2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC3A/Esac3aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC4A/Esac4aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC5A/Esac5aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC6A/Esac6aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC7B/Esac7bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC8B/Esac8bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC8BGE/Esac8bgeData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC2A/Esdc2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC3A/Esdc3aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC4B/Esdc4bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST1A/Esst1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST2A/Esst2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST3A/Esst3aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST4B/Esst4bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST5B/Esst5bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST6B/Esst6bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESURRY/EsurryData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC1/Exac1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC1A/Exac1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC1M/Exac1mData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC2/Exac2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC3/Exac3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC3A/Exac3aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC4/Exac4Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC6A/Exac6aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC8B/Exac8bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBAS/ExbasData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBBC/ExbbcData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC1/Exdc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2A/Exdc2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2GE/Exdc2geData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2PTI/Exdc2ptiData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC4/Exdc4Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXELI/ExeliData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXIVO/ExivoData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXPIC1/Expic1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST1GE/Exst1geData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST1PTI/Exst1ptiData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST2/Exst2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST2A/Exst2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST3/Exst3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST3A/Exst3aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST4B/Exst4bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET2/Ieeet2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET3/Ieeet3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET4/Ieeet4Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET5/Ieeet5Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEEX1/Ieeex1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEEX2/Ieeex2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEEX3/Ieeex3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEEX4/Ieeex4Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1A/Ieet1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1B/Ieet1bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET5A/Ieet5aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEX2A/Ieex2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IVOEX/IvoexData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/MEXS/MexsData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/RexsData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXSY1/Rexsy1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXSYS/RexsysData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXSGE/SexsgeData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST10C/St10cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST1C/St1cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST2C/St2cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST3C/St3cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST4C/St4cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST5C/St5cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST6C/St6cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST6CPTI/St6cptiData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST7C/St7cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST8C/St8cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST9C/St9cData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/TEXS/TexsData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/URST5T/Urst5tData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BBGOV1/Bbgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGG/BpaggData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGH/BpaghData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTA/BpagstaData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTB/BpagstbData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTC/BpagstcData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGWTW/BpagwtwData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CCBT1/Ccbt1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CRCMGV/CrcmgvData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV/DegovData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV1/Degov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/G2WSCC/G2wsccData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GAST2A/Gast2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GAST2AAIR/Gast2aairData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTD/GastdData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTGE/GastgeData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTWD/GastwdData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTWDAIR/GastwdairData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV1/Ggov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV2/Ggov2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV3/Ggov3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GPWSCC/GpwsccData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6B/H6bData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6E/H6eData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HRSGSimple/HrsgsimpleData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYG3/Hyg3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV2/Hygov2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV4/Hygov4Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVD/HygovdData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVR/HygovrData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1/Ieeeg1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1PID/Ieeeg1pidData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG2/Ieeeg2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3/Ieeeg3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3GE/Ieeeg3geData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGO/IeesgoData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGOD/IeesgodData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/ISOGOV1/Isogov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/PIDGOV/PidgovData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV1D/Tgov1dData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV2/Tgov2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV3/Tgov3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV5/Tgov5Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TURCZT/TurcztData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCBGT/UcbgtData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCCPSS/UccpssData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UHRSG/UhrsgData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/URGS3T/Urgs3tData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/W2301/W2301Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WEHGOV/WehgovData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WESGOV/WesgovData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTGE/WndtgeData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTRB/WndtrbData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WPIDHY/WpidhyData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSHYDD/WshyddData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSHYGP/WshygpData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSIEG1/Wsieg1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT12T1/Wt12t1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT1T/Wt1tData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT3T/Wt3tData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT3T1/Wt3t1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT4T/Wt4tData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTDTA1/Wtdta1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTGTA/WtgtaData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTGTB/WtgtbData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPAINDUCTIONMOTORI/BpainductionmotoriData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPATYPELA/BpatypelaData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPATYPELB/BpatypelbData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5/Cim5Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5PTR/Cim5ptrData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM6/Cim6Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIMTR2/Cimtr2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIMW/CimwData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMLD/CmldData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMPLDW/CmpldwData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMPLDWNF/CmpldwnfData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/DLIGHT/DlightData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/EXTL/ExtlData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/IEEL/IeelData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1P/Indmot1pData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1PPTR/Indmot1pptrData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT3PA/Indmot3paData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LD1PAC/Ld1pacData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDELEC/LdelecData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDEV1/Ldev1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDFR/LdfrData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDVFDA/LdvfdaData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTOR1/Motor1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORC/MotorcData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORCMP/MotorcmpData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORW/MotorwData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORX/MotorxData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC2/Perc2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/WSCC/WsccData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/BPASF/BpasfData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEE2ST/Iee2stData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IVOST/IvostData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PFQRG/PfqrgData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS1A/Pss1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS2A/Pss2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS2B/Pss2bData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS2C/Pss2cData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3B/Pss3bData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3C/Pss3cData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS4B/Pss4bData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS4C/Pss4cData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS5C/Pss5cData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS6C/Pss6cData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS7C/Pss7cData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSB/PsssbData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSH/PssshData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST1/Ptist1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST3/Ptist3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/ST2CUT/St2cutData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB1/Stab1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB2A/Stab2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB3/Stab3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB4/Stab4Data.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STBSVC/StbsvcData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/WSCCST/WsccstData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENPWFluxDecay/GenPwFluxDecayData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENPWTwoAxis/GenPwTwoAxisData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENQEC/GenqecData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENQEJ/GenqejData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROE/GenroeData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAE/GensaeData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPF/GentpfData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPJ/GentpjData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTRA/GentraData.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/ReecbData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/RegcaData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/ScrxData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPtiData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/GensalData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// A structure containing all of the data needed to reproduce a
    /// system model
    ///
    /// In particular, this structure is modeled after the grid dynamics
    /// case format, which is described within `INPUT_FORMAT.md`
    template <typename real_type = double, typename index_type = size_t>
    struct SystemModelData
    {
      using RealT             = real_type;
      using IdxT              = index_type;
      using BranchDataT       = BranchData<RealT, IdxT>;
      using BusDataT          = BusData<RealT, IdxT>;
      using RegcaDataT        = Converter::RegcaData<RealT, IdxT>;
      using ReecbDataT        = Controller::ReecbData<RealT, IdxT>;
      using RepcaDataT        = Controller::RepcaData<RealT, IdxT>;
      using Tgov1DataT        = Governor::Tgov1Data<RealT, IdxT>;
      using Esdc1aDataT       = Exciter::Esdc1aData<RealT, IdxT>;
      using GastPtiDataT      = Governor::GastPtiData<RealT, IdxT>;
      using HygovDataT        = Governor::HygovData<RealT, IdxT>;
      using Ieeet1DataT       = Exciter::Ieeet1Data<RealT, IdxT>;
      using ScrxDataT         = Exciter::ScrxData<RealT, IdxT>;
      using SexsPtiDataT      = Exciter::SexsPtiData<RealT, IdxT>;
      using IeeestDataT       = Stabilizer::IeeestData<RealT, IdxT>;
      using GenrouDataT       = GenrouData<RealT, IdxT>;
      using GensalDataT       = GensalData<RealT, IdxT>;
      using GenClassicalDataT = GenClassicalData<RealT, IdxT>;
      using LoadZDataT        = LoadZData<RealT, IdxT>;
      using LoadZIPDataT      = LoadZIPData<RealT, IdxT>;
      using ConstantSourceT   = ConstantSignalSourceData<RealT, IdxT>;
      using FunctionSourceT   = FunctionSignalSourceData<RealT, IdxT>;
      using CbestDataT = Converter::CbestData<RealT, IdxT>;
      using ChsvctDataT = Converter::ChsvctData<RealT, IdxT>;
      using Cimtr1DataT = Converter::Cimtr1Data<RealT, IdxT>;
      using Cimtr3DataT = Converter::Cimtr3Data<RealT, IdxT>;
      using CstattDataT = Converter::CstattData<RealT, IdxT>;
      using Csvgn1DataT = Converter::Csvgn1Data<RealT, IdxT>;
      using Csvgn3DataT = Converter::Csvgn3Data<RealT, IdxT>;
      using Csvgn5DataT = Converter::Csvgn5Data<RealT, IdxT>;
      using Csvgn6DataT = Converter::Csvgn6Data<RealT, IdxT>;
      using DeraDataT = Converter::DeraData<RealT, IdxT>;
      using DgpvDataT = Converter::DgpvData<RealT, IdxT>;
      using GenindDataT = Converter::GenindData<RealT, IdxT>;
      using GenwriDataT = Converter::GenwriData<RealT, IdxT>;
      using GewtgDataT = Converter::GewtgData<RealT, IdxT>;
      using Pv1gDataT = Converter::Pv1gData<RealT, IdxT>;
      using Pvd1DataT = Converter::Pvd1Data<RealT, IdxT>;
      using RegcbDataT = Converter::RegcbData<RealT, IdxT>;
      using RegccDataT = Converter::RegccData<RealT, IdxT>;
      using Regfma1DataT = Converter::Regfma1Data<RealT, IdxT>;
      using Regfmb1DataT = Converter::Regfmb1Data<RealT, IdxT>;
      using Regfmc1DataT = Converter::Regfmc1Data<RealT, IdxT>;
      using StconDataT = Converter::StconData<RealT, IdxT>;
      using SvcwscDataT = Converter::SvcwscData<RealT, IdxT>;
      using Svsmo1DataT = Converter::Svsmo1Data<RealT, IdxT>;
      using Svsmo3DataT = Converter::Svsmo3Data<RealT, IdxT>;
      using Vhvdc1DataT = Converter::Vhvdc1Data<RealT, IdxT>;
      using Vhvdc2DataT = Converter::Vhvdc2Data<RealT, IdxT>;
      using VscdctDataT = Converter::VscdctData<RealT, IdxT>;
      using VwsccDataT = Converter::VwsccData<RealT, IdxT>;
      using Wt1gDataT = Converter::Wt1gData<RealT, IdxT>;
      using Wt1g1DataT = Converter::Wt1g1Data<RealT, IdxT>;
      using Wt2gDataT = Converter::Wt2gData<RealT, IdxT>;
      using Wt2g1DataT = Converter::Wt2g1Data<RealT, IdxT>;
      using Wt3gDataT = Converter::Wt3gData<RealT, IdxT>;
      using Wt3g1DataT = Converter::Wt3g1Data<RealT, IdxT>;
      using Wt3g2DataT = Converter::Wt3g2Data<RealT, IdxT>;
      using Wt4gDataT = Converter::Wt4gData<RealT, IdxT>;
      using Wt4g1DataT = Converter::Wt4g1Data<RealT, IdxT>;
      using Wtdta1DataT = Governor::Wtdta1Data<RealT, IdxT>;
      using WtgtaDataT = Governor::WtgtaData<RealT, IdxT>;
      using WtgtbDataT = Governor::WtgtbData<RealT, IdxT>;
      using WtgaraDataT = Controller::WtgaraData<RealT, IdxT>;
      using WtgtrqaDataT = Controller::WtgtrqaData<RealT, IdxT>;
      using WtgptaDataT = Controller::WtgptaData<RealT, IdxT>;
      using WtgptbDataT = Controller::WtgptbData<RealT, IdxT>;
      using Wt2eDataT = Controller::Wt2eData<RealT, IdxT>;
      using Wt2e1DataT = Controller::Wt2e1Data<RealT, IdxT>;
      using Wt1tDataT = Governor::Wt1tData<RealT, IdxT>;
      using Wt12t1DataT = Governor::Wt12t1Data<RealT, IdxT>;
      using Wt2pDataT = Controller::Wt2pData<RealT, IdxT>;
      using Wt12a1DataT = Controller::Wt12a1Data<RealT, IdxT>;
      using Wt3e1DataT = Controller::Wt3e1Data<RealT, IdxT>;
      using Wt4eDataT = Controller::Wt4eData<RealT, IdxT>;
      using Wt4e1DataT = Controller::Wt4e1Data<RealT, IdxT>;
      using Exwtg1DataT = Controller::Exwtg1Data<RealT, IdxT>;
      using ExwtgeDataT = Controller::ExwtgeData<RealT, IdxT>;
      using EwtgfcDataT = Controller::EwtgfcData<RealT, IdxT>;
      using WndtgeDataT = Governor::WndtgeData<RealT, IdxT>;
      using WndtrbDataT = Governor::WndtrbData<RealT, IdxT>;
      using Wt3tDataT = Governor::Wt3tData<RealT, IdxT>;
      using Wt3t1DataT = Governor::Wt3t1Data<RealT, IdxT>;
      using Wt3p1DataT = Controller::Wt3p1Data<RealT, IdxT>;
      using Wt4tDataT = Governor::Wt4tData<RealT, IdxT>;
      using Pv1eDataT = Controller::Pv1eData<RealT, IdxT>;
      using ReecaDataT = Controller::ReecaData<RealT, IdxT>;
      using ReeccDataT = Controller::ReeccData<RealT, IdxT>;
      using ReecdDataT = Controller::ReecdData<RealT, IdxT>;
      using ReeceDataT = Controller::ReeceData<RealT, IdxT>;
      using WtgwgoaDataT = Controller::WtgwgoaData<RealT, IdxT>;
      using Lcfb1DataT = Controller::Lcfb1Data<RealT, IdxT>;
      using Lcfb1ptiDataT = Controller::Lcfb1ptiData<RealT, IdxT>;
      using Pauxss1aDataT = Controller::Pauxss1aData<RealT, IdxT>;
      using Pf1DataT = Controller::Pf1Data<RealT, IdxT>;
      using Pf2DataT = Controller::Pf2Data<RealT, IdxT>;
      using RepcbDataT = Controller::RepcbData<RealT, IdxT>;
      using RepccDataT = Controller::RepccData<RealT, IdxT>;
      using RepcdDataT = Controller::RepcdData<RealT, IdxT>;
      using Repcgfmc1DataT = Controller::Repcgfmc1Data<RealT, IdxT>;
      using Var1DataT = Controller::Var1Data<RealT, IdxT>;
      using Var2DataT = Controller::Var2Data<RealT, IdxT>;
      using Bbgov1DataT = Governor::Bbgov1Data<RealT, IdxT>;
      using BpaggDataT = Governor::BpaggData<RealT, IdxT>;
      using BpaghDataT = Governor::BpaghData<RealT, IdxT>;
      using BpagstaDataT = Governor::BpagstaData<RealT, IdxT>;
      using BpagstbDataT = Governor::BpagstbData<RealT, IdxT>;
      using BpagstcDataT = Governor::BpagstcData<RealT, IdxT>;
      using BpagwtwDataT = Governor::BpagwtwData<RealT, IdxT>;
      using Ccbt1DataT = Governor::Ccbt1Data<RealT, IdxT>;
      using CrcmgvDataT = Governor::CrcmgvData<RealT, IdxT>;
      using DegovDataT = Governor::DegovData<RealT, IdxT>;
      using Degov1DataT = Governor::Degov1Data<RealT, IdxT>;
      using G2wsccDataT = Governor::G2wsccData<RealT, IdxT>;
      using Gast2aDataT = Governor::Gast2aData<RealT, IdxT>;
      using Gast2aairDataT = Governor::Gast2aairData<RealT, IdxT>;
      using GastdDataT = Governor::GastdData<RealT, IdxT>;
      using GastgeDataT = Governor::GastgeData<RealT, IdxT>;
      using GastwdDataT = Governor::GastwdData<RealT, IdxT>;
      using GastwdairDataT = Governor::GastwdairData<RealT, IdxT>;
      using Ggov1DataT = Governor::Ggov1Data<RealT, IdxT>;
      using Ggov2DataT = Governor::Ggov2Data<RealT, IdxT>;
      using Ggov3DataT = Governor::Ggov3Data<RealT, IdxT>;
      using GpwsccDataT = Governor::GpwsccData<RealT, IdxT>;
      using H6bDataT = Governor::H6bData<RealT, IdxT>;
      using H6eDataT = Governor::H6eData<RealT, IdxT>;
      using HrsgsimpleDataT = Governor::HrsgsimpleData<RealT, IdxT>;
      using Hyg3DataT = Governor::Hyg3Data<RealT, IdxT>;
      using Hygov2DataT = Governor::Hygov2Data<RealT, IdxT>;
      using Hygov4DataT = Governor::Hygov4Data<RealT, IdxT>;
      using HygovdDataT = Governor::HygovdData<RealT, IdxT>;
      using HygovrDataT = Governor::HygovrData<RealT, IdxT>;
      using Ieeeg1DataT = Governor::Ieeeg1Data<RealT, IdxT>;
      using Ieeeg1pidDataT = Governor::Ieeeg1pidData<RealT, IdxT>;
      using Ieeeg2DataT = Governor::Ieeeg2Data<RealT, IdxT>;
      using Ieeeg3DataT = Governor::Ieeeg3Data<RealT, IdxT>;
      using Ieeeg3geDataT = Governor::Ieeeg3geData<RealT, IdxT>;
      using IeesgoDataT = Governor::IeesgoData<RealT, IdxT>;
      using IeesgodDataT = Governor::IeesgodData<RealT, IdxT>;
      using Isogov1DataT = Governor::Isogov1Data<RealT, IdxT>;
      using PidgovDataT = Governor::PidgovData<RealT, IdxT>;
      using Tgov1dDataT = Governor::Tgov1dData<RealT, IdxT>;
      using Tgov2DataT = Governor::Tgov2Data<RealT, IdxT>;
      using Tgov3DataT = Governor::Tgov3Data<RealT, IdxT>;
      using Tgov5DataT = Governor::Tgov5Data<RealT, IdxT>;
      using TurcztDataT = Governor::TurcztData<RealT, IdxT>;
      using UcbgtDataT = Governor::UcbgtData<RealT, IdxT>;
      using UccpssDataT = Governor::UccpssData<RealT, IdxT>;
      using UhrsgDataT = Governor::UhrsgData<RealT, IdxT>;
      using Urgs3tDataT = Governor::Urgs3tData<RealT, IdxT>;
      using W2301DataT = Governor::W2301Data<RealT, IdxT>;
      using WehgovDataT = Governor::WehgovData<RealT, IdxT>;
      using WesgovDataT = Governor::WesgovData<RealT, IdxT>;
      using WpidhyDataT = Governor::WpidhyData<RealT, IdxT>;
      using WshyddDataT = Governor::WshyddData<RealT, IdxT>;
      using WshygpDataT = Governor::WshygpData<RealT, IdxT>;
      using Wsieg1DataT = Governor::Wsieg1Data<RealT, IdxT>;
      using Ac10cDataT = Exciter::Ac10cData<RealT, IdxT>;
      using Ac11cDataT = Exciter::Ac11cData<RealT, IdxT>;
      using Ac1cDataT = Exciter::Ac1cData<RealT, IdxT>;
      using Ac2cDataT = Exciter::Ac2cData<RealT, IdxT>;
      using Ac3cDataT = Exciter::Ac3cData<RealT, IdxT>;
      using Ac4cDataT = Exciter::Ac4cData<RealT, IdxT>;
      using Ac5cDataT = Exciter::Ac5cData<RealT, IdxT>;
      using Ac6cDataT = Exciter::Ac6cData<RealT, IdxT>;
      using Ac7cDataT = Exciter::Ac7cData<RealT, IdxT>;
      using Ac8bDataT = Exciter::Ac8bData<RealT, IdxT>;
      using Ac8cDataT = Exciter::Ac8cData<RealT, IdxT>;
      using Ac9cDataT = Exciter::Ac9cData<RealT, IdxT>;
      using Bbsex1DataT = Exciter::Bbsex1Data<RealT, IdxT>;
      using BpaeaDataT = Exciter::BpaeaData<RealT, IdxT>;
      using BpaebDataT = Exciter::BpaebData<RealT, IdxT>;
      using BpaecDataT = Exciter::BpaecData<RealT, IdxT>;
      using BpaedDataT = Exciter::BpaedData<RealT, IdxT>;
      using BpaefDataT = Exciter::BpaefData<RealT, IdxT>;
      using BpaegDataT = Exciter::BpaegData<RealT, IdxT>;
      using BpaejDataT = Exciter::BpaejData<RealT, IdxT>;
      using BpaekDataT = Exciter::BpaekData<RealT, IdxT>;
      using BpafaDataT = Exciter::BpafaData<RealT, IdxT>;
      using BpafbDataT = Exciter::BpafbData<RealT, IdxT>;
      using BpafcDataT = Exciter::BpafcData<RealT, IdxT>;
      using BpafdDataT = Exciter::BpafdData<RealT, IdxT>;
      using BpafeDataT = Exciter::BpafeData<RealT, IdxT>;
      using BpaffDataT = Exciter::BpaffData<RealT, IdxT>;
      using BpafgDataT = Exciter::BpafgData<RealT, IdxT>;
      using BpafhDataT = Exciter::BpafhData<RealT, IdxT>;
      using BpafjDataT = Exciter::BpafjData<RealT, IdxT>;
      using BpafkDataT = Exciter::BpafkData<RealT, IdxT>;
      using BpaflDataT = Exciter::BpaflData<RealT, IdxT>;
      using CelinDataT = Exciter::CelinData<RealT, IdxT>;
      using Dc1cDataT = Exciter::Dc1cData<RealT, IdxT>;
      using Dc2cDataT = Exciter::Dc2cData<RealT, IdxT>;
      using Dc4cDataT = Exciter::Dc4cData<RealT, IdxT>;
      using Emac1tDataT = Exciter::Emac1tData<RealT, IdxT>;
      using Esac1aDataT = Exciter::Esac1aData<RealT, IdxT>;
      using Esac2aDataT = Exciter::Esac2aData<RealT, IdxT>;
      using Esac3aDataT = Exciter::Esac3aData<RealT, IdxT>;
      using Esac4aDataT = Exciter::Esac4aData<RealT, IdxT>;
      using Esac5aDataT = Exciter::Esac5aData<RealT, IdxT>;
      using Esac6aDataT = Exciter::Esac6aData<RealT, IdxT>;
      using Esac7bDataT = Exciter::Esac7bData<RealT, IdxT>;
      using Esac8bDataT = Exciter::Esac8bData<RealT, IdxT>;
      using Esac8bgeDataT = Exciter::Esac8bgeData<RealT, IdxT>;
      using Esdc2aDataT = Exciter::Esdc2aData<RealT, IdxT>;
      using Esdc3aDataT = Exciter::Esdc3aData<RealT, IdxT>;
      using Esdc4bDataT = Exciter::Esdc4bData<RealT, IdxT>;
      using Esst1aDataT = Exciter::Esst1aData<RealT, IdxT>;
      using Esst2aDataT = Exciter::Esst2aData<RealT, IdxT>;
      using Esst3aDataT = Exciter::Esst3aData<RealT, IdxT>;
      using Esst4bDataT = Exciter::Esst4bData<RealT, IdxT>;
      using Esst5bDataT = Exciter::Esst5bData<RealT, IdxT>;
      using Esst6bDataT = Exciter::Esst6bData<RealT, IdxT>;
      using Esst7bDataT = Exciter::Esst7bData<RealT, IdxT>;
      using EsurryDataT = Exciter::EsurryData<RealT, IdxT>;
      using Ex2000DataT = Exciter::Ex2000Data<RealT, IdxT>;
      using Exac1DataT = Exciter::Exac1Data<RealT, IdxT>;
      using Exac1aDataT = Exciter::Exac1aData<RealT, IdxT>;
      using Exac1mDataT = Exciter::Exac1mData<RealT, IdxT>;
      using Exac2DataT = Exciter::Exac2Data<RealT, IdxT>;
      using Exac3DataT = Exciter::Exac3Data<RealT, IdxT>;
      using Exac3aDataT = Exciter::Exac3aData<RealT, IdxT>;
      using Exac4DataT = Exciter::Exac4Data<RealT, IdxT>;
      using Exac6aDataT = Exciter::Exac6aData<RealT, IdxT>;
      using Exac8bDataT = Exciter::Exac8bData<RealT, IdxT>;
      using ExbasDataT = Exciter::ExbasData<RealT, IdxT>;
      using ExbbcDataT = Exciter::ExbbcData<RealT, IdxT>;
      using Exdc1DataT = Exciter::Exdc1Data<RealT, IdxT>;
      using Exdc2aDataT = Exciter::Exdc2aData<RealT, IdxT>;
      using Exdc2geDataT = Exciter::Exdc2geData<RealT, IdxT>;
      using Exdc2ptiDataT = Exciter::Exdc2ptiData<RealT, IdxT>;
      using Exdc4DataT = Exciter::Exdc4Data<RealT, IdxT>;
      using ExeliDataT = Exciter::ExeliData<RealT, IdxT>;
      using ExivoDataT = Exciter::ExivoData<RealT, IdxT>;
      using Expic1DataT = Exciter::Expic1Data<RealT, IdxT>;
      using Exst1geDataT = Exciter::Exst1geData<RealT, IdxT>;
      using Exst1ptiDataT = Exciter::Exst1ptiData<RealT, IdxT>;
      using Exst2DataT = Exciter::Exst2Data<RealT, IdxT>;
      using Exst2aDataT = Exciter::Exst2aData<RealT, IdxT>;
      using Exst3DataT = Exciter::Exst3Data<RealT, IdxT>;
      using Exst3aDataT = Exciter::Exst3aData<RealT, IdxT>;
      using Exst4bDataT = Exciter::Exst4bData<RealT, IdxT>;
      using Ieeet2DataT = Exciter::Ieeet2Data<RealT, IdxT>;
      using Ieeet3DataT = Exciter::Ieeet3Data<RealT, IdxT>;
      using Ieeet4DataT = Exciter::Ieeet4Data<RealT, IdxT>;
      using Ieeet5DataT = Exciter::Ieeet5Data<RealT, IdxT>;
      using Ieeex1DataT = Exciter::Ieeex1Data<RealT, IdxT>;
      using Ieeex2DataT = Exciter::Ieeex2Data<RealT, IdxT>;
      using Ieeex3DataT = Exciter::Ieeex3Data<RealT, IdxT>;
      using Ieeex4DataT = Exciter::Ieeex4Data<RealT, IdxT>;
      using Ieet1aDataT = Exciter::Ieet1aData<RealT, IdxT>;
      using Ieet1bDataT = Exciter::Ieet1bData<RealT, IdxT>;
      using Ieet5aDataT = Exciter::Ieet5aData<RealT, IdxT>;
      using Ieex2aDataT = Exciter::Ieex2aData<RealT, IdxT>;
      using IvoexDataT = Exciter::IvoexData<RealT, IdxT>;
      using MexsDataT = Exciter::MexsData<RealT, IdxT>;
      using RexsDataT = Exciter::RexsData<RealT, IdxT>;
      using Rexsy1DataT = Exciter::Rexsy1Data<RealT, IdxT>;
      using RexsysDataT = Exciter::RexsysData<RealT, IdxT>;
      using SexsgeDataT = Exciter::SexsgeData<RealT, IdxT>;
      using St10cDataT = Exciter::St10cData<RealT, IdxT>;
      using St1cDataT = Exciter::St1cData<RealT, IdxT>;
      using St2cDataT = Exciter::St2cData<RealT, IdxT>;
      using St3cDataT = Exciter::St3cData<RealT, IdxT>;
      using St4cDataT = Exciter::St4cData<RealT, IdxT>;
      using St5cDataT = Exciter::St5cData<RealT, IdxT>;
      using St6cDataT = Exciter::St6cData<RealT, IdxT>;
      using St6cptiDataT = Exciter::St6cptiData<RealT, IdxT>;
      using St7cDataT = Exciter::St7cData<RealT, IdxT>;
      using St8cDataT = Exciter::St8cData<RealT, IdxT>;
      using St9cDataT = Exciter::St9cData<RealT, IdxT>;
      using TexsDataT = Exciter::TexsData<RealT, IdxT>;
      using Urst5tDataT = Exciter::Urst5tData<RealT, IdxT>;
      using Basoel2DataT = Controller::Basoel2Data<RealT, IdxT>;
      using BpasfDataT = Stabilizer::BpasfData<RealT, IdxT>;
      using Iee2stDataT = Stabilizer::Iee2stData<RealT, IdxT>;
      using IvostDataT = Stabilizer::IvostData<RealT, IdxT>;
      using Maxex1DataT = Controller::Maxex1Data<RealT, IdxT>;
      using Maxex2DataT = Controller::Maxex2Data<RealT, IdxT>;
      using Mnlex1DataT = Controller::Mnlex1Data<RealT, IdxT>;
      using Mnlex2DataT = Controller::Mnlex2Data<RealT, IdxT>;
      using Mnlex3DataT = Controller::Mnlex3Data<RealT, IdxT>;
      using Oel1DataT = Controller::Oel1Data<RealT, IdxT>;
      using Oel1bDataT = Controller::Oel1bData<RealT, IdxT>;
      using Oel2cDataT = Controller::Oel2cData<RealT, IdxT>;
      using Oel3cDataT = Controller::Oel3cData<RealT, IdxT>;
      using Oel4cDataT = Controller::Oel4cData<RealT, IdxT>;
      using Oel5cDataT = Controller::Oel5cData<RealT, IdxT>;
      using PfqrgDataT = Stabilizer::PfqrgData<RealT, IdxT>;
      using Pss1aDataT = Stabilizer::Pss1aData<RealT, IdxT>;
      using Pss2aDataT = Stabilizer::Pss2aData<RealT, IdxT>;
      using Pss2bDataT = Stabilizer::Pss2bData<RealT, IdxT>;
      using Pss2cDataT = Stabilizer::Pss2cData<RealT, IdxT>;
      using Pss3bDataT = Stabilizer::Pss3bData<RealT, IdxT>;
      using Pss3cDataT = Stabilizer::Pss3cData<RealT, IdxT>;
      using Pss4bDataT = Stabilizer::Pss4bData<RealT, IdxT>;
      using Pss4cDataT = Stabilizer::Pss4cData<RealT, IdxT>;
      using Pss5cDataT = Stabilizer::Pss5cData<RealT, IdxT>;
      using Pss6cDataT = Stabilizer::Pss6cData<RealT, IdxT>;
      using Pss7cDataT = Stabilizer::Pss7cData<RealT, IdxT>;
      using PsssbDataT = Stabilizer::PsssbData<RealT, IdxT>;
      using PssshDataT = Stabilizer::PssshData<RealT, IdxT>;
      using Ptist1DataT = Stabilizer::Ptist1Data<RealT, IdxT>;
      using Ptist3DataT = Stabilizer::Ptist3Data<RealT, IdxT>;
      using Scl1cDataT = Controller::Scl1cData<RealT, IdxT>;
      using Scl2cDataT = Controller::Scl2cData<RealT, IdxT>;
      using St2cutDataT = Stabilizer::St2cutData<RealT, IdxT>;
      using Stab1DataT = Stabilizer::Stab1Data<RealT, IdxT>;
      using Stab2aDataT = Stabilizer::Stab2aData<RealT, IdxT>;
      using Stab3DataT = Stabilizer::Stab3Data<RealT, IdxT>;
      using Stab4DataT = Stabilizer::Stab4Data<RealT, IdxT>;
      using StbsvcDataT = Stabilizer::StbsvcData<RealT, IdxT>;
      using Uel1DataT = Controller::Uel1Data<RealT, IdxT>;
      using Uel2DataT = Controller::Uel2Data<RealT, IdxT>;
      using Uel2cDataT = Controller::Uel2cData<RealT, IdxT>;
      using WsccstDataT = Stabilizer::WsccstData<RealT, IdxT>;
      using GenPwFluxDecayDataT = GenPwFluxDecayData<RealT, IdxT>;
      using GenPwTwoAxisDataT = GenPwTwoAxisData<RealT, IdxT>;
      using GenqecDataT = GenqecData<RealT, IdxT>;
      using GenqejDataT = GenqejData<RealT, IdxT>;
      using GenroeDataT = GenroeData<RealT, IdxT>;
      using GensaeDataT = GensaeData<RealT, IdxT>;
      using GentpfDataT = GentpfData<RealT, IdxT>;
      using GentpjDataT = GentpjData<RealT, IdxT>;
      using GentraDataT = GentraData<RealT, IdxT>;
      using BpainductionmotoriDataT = BpainductionmotoriData<RealT, IdxT>;
      using BpatypelaDataT = BpatypelaData<RealT, IdxT>;
      using BpatypelbDataT = BpatypelbData<RealT, IdxT>;
      using Cim5DataT = Cim5Data<RealT, IdxT>;
      using Cim5ptrDataT = Cim5ptrData<RealT, IdxT>;
      using Cim6DataT = Cim6Data<RealT, IdxT>;
      using Cimtr2DataT = Cimtr2Data<RealT, IdxT>;
      using CimwDataT = CimwData<RealT, IdxT>;
      using CmldDataT = CmldData<RealT, IdxT>;
      using CmpldwDataT = CmpldwData<RealT, IdxT>;
      using CmpldwnfDataT = CmpldwnfData<RealT, IdxT>;
      using DlightDataT = DlightData<RealT, IdxT>;
      using ExtlDataT = ExtlData<RealT, IdxT>;
      using IeelDataT = IeelData<RealT, IdxT>;
      using Indmot1pDataT = Indmot1pData<RealT, IdxT>;
      using Indmot1pptrDataT = Indmot1pptrData<RealT, IdxT>;
      using Indmot3paDataT = Indmot3paData<RealT, IdxT>;
      using Ld1pacDataT = Ld1pacData<RealT, IdxT>;
      using LdelecDataT = LdelecData<RealT, IdxT>;
      using Ldev1DataT = Ldev1Data<RealT, IdxT>;
      using LdfrDataT = LdfrData<RealT, IdxT>;
      using LdvfdaDataT = LdvfdaData<RealT, IdxT>;
      using Motor1DataT = Motor1Data<RealT, IdxT>;
      using MotorcDataT = MotorcData<RealT, IdxT>;
      using MotorcmpDataT = MotorcmpData<RealT, IdxT>;
      using MotorwDataT = MotorwData<RealT, IdxT>;
      using MotorxDataT = MotorxData<RealT, IdxT>;
      using Perc1DataT = Perc1Data<RealT, IdxT>;
      using Perc2DataT = Perc2Data<RealT, IdxT>;
      using WsccDataT = WsccData<RealT, IdxT>;
      using SignalDataT       = Signals::SignalConnectorData<RealT, IdxT>;

      /// The version of the grid dynamics case format this system model was
      /// parsed from
      ///
      /// If not relevant (i.e. if not working in the context of the case
      /// format), this will not contain a value
      std::optional<double> format_version;

      /// The revision of the grid dynamics case format this system model was
      /// parsed from
      ///
      /// If not relevant (i.e. not working in the context of the case
      /// format), this will not contain a value
      std::optional<unsigned short> format_revision;

      /// A name for the case this model describes
      std::string case_name;

      /// A date and time relevant to the case being described by this model
      ///
      /// TODO: this should probably use the chrono header instead of just
      ///       being a string
      std::optional<std::string> case_date_time;

      /// A description of the case this model describes
      std::string case_description;

      /// Additional comments about the case being described by this model
      std::string case_comments;

      RealT freq_base{60.0};  ///< System frequency base in Hz
      RealT va_base{100.0e6}; ///< System power base in VA

      /// @todo Create an enum identifying all available component models and
      /// consolidate components in a single container.
      /// - Convert string to enum
      /// - Associate component type to its corresponding enum
      /// - Consolidate components to allow writing to them using the enum as the argument
      std::vector<BusDataT>          bus;             ///< Buses within the model
      std::vector<BranchDataT>       branch;          ///< Branches within the model
      std::vector<RegcaDataT>        regca;           ///< REGCA converter instances within the model
      std::vector<ReecbDataT>        reecb;           ///< REECB electrical controllers within the model
      std::vector<RepcaDataT>        repca;           ///< REPCA plant controllers within the model
      std::vector<GenrouDataT>       genrou;          ///< GENROU instances within the model
      std::vector<GensalDataT>       gensal;          ///< GENSAL instances within the model
      std::vector<GenClassicalDataT> genclassical;    ///< Classical generator instances within the model
      std::vector<LoadZDataT>        loadz;           ///< LoadZ instances within the model
      std::vector<LoadZIPDataT>      loadzip;         ///< LoadZIP instances within the model
      std::vector<Tgov1DataT>        gov;             ///< Governors within the model
      std::vector<Esdc1aDataT>       esdc1a;          ///< ESDC1A exciters within the model
      std::vector<GastPtiDataT>      gastpti;         ///< GASTPTI governors within the model
      std::vector<HygovDataT>        hygov;           ///< HYGOV governors within the model
      std::vector<Ieeet1DataT>       exciter;         ///< Exciters within the model
      std::vector<ScrxDataT>         scrx;            ///< SCRX exciters within the model
      std::vector<SexsPtiDataT>      sexspti;         ///< SEXS-PTI exciters within the model
      std::vector<IeeestDataT>       stabilizer;      ///< Stabilizers within the model
      std::vector<ConstantSourceT>   constant_source; ///< Constant signal sources within the model
      std::vector<FunctionSourceT>   function_source; ///< Function signal sources within the model
      std::vector<CbestDataT> cbest;
      std::vector<ChsvctDataT> chsvct;
      std::vector<Cimtr1DataT> cimtr1;
      std::vector<Cimtr3DataT> cimtr3;
      std::vector<CstattDataT> cstatt;
      std::vector<Csvgn1DataT> csvgn1;
      std::vector<Csvgn3DataT> csvgn3;
      std::vector<Csvgn5DataT> csvgn5;
      std::vector<Csvgn6DataT> csvgn6;
      std::vector<DeraDataT> dera;
      std::vector<DgpvDataT> dgpv;
      std::vector<GenindDataT> genind;
      std::vector<GenwriDataT> genwri;
      std::vector<GewtgDataT> gewtg;
      std::vector<Pv1gDataT> pv1g;
      std::vector<Pvd1DataT> pvd1;
      std::vector<RegcbDataT> regcb;
      std::vector<RegccDataT> regcc;
      std::vector<Regfma1DataT> regfma1;
      std::vector<Regfmb1DataT> regfmb1;
      std::vector<Regfmc1DataT> regfmc1;
      std::vector<StconDataT> stcon;
      std::vector<SvcwscDataT> svcwsc;
      std::vector<Svsmo1DataT> svsmo1;
      std::vector<Svsmo3DataT> svsmo3;
      std::vector<Vhvdc1DataT> vhvdc1;
      std::vector<Vhvdc2DataT> vhvdc2;
      std::vector<VscdctDataT> vscdct;
      std::vector<VwsccDataT> vwscc;
      std::vector<Wt1gDataT> wt1g;
      std::vector<Wt1g1DataT> wt1g1;
      std::vector<Wt2gDataT> wt2g;
      std::vector<Wt2g1DataT> wt2g1;
      std::vector<Wt3gDataT> wt3g;
      std::vector<Wt3g1DataT> wt3g1;
      std::vector<Wt3g2DataT> wt3g2;
      std::vector<Wt4gDataT> wt4g;
      std::vector<Wt4g1DataT> wt4g1;
      std::vector<Wtdta1DataT> wtdta1;
      std::vector<WtgtaDataT> wtgta;
      std::vector<WtgtbDataT> wtgtb;
      std::vector<WtgaraDataT> wtgara;
      std::vector<WtgtrqaDataT> wtgtrqa;
      std::vector<WtgptaDataT> wtgpta;
      std::vector<WtgptbDataT> wtgptb;
      std::vector<Wt2eDataT> wt2e;
      std::vector<Wt2e1DataT> wt2e1;
      std::vector<Wt1tDataT> wt1t;
      std::vector<Wt12t1DataT> wt12t1;
      std::vector<Wt2pDataT> wt2p;
      std::vector<Wt12a1DataT> wt12a1;
      std::vector<Wt3e1DataT> wt3e1;
      std::vector<Wt4eDataT> wt4e;
      std::vector<Wt4e1DataT> wt4e1;
      std::vector<Exwtg1DataT> exwtg1;
      std::vector<ExwtgeDataT> exwtge;
      std::vector<EwtgfcDataT> ewtgfc;
      std::vector<WndtgeDataT> wndtge;
      std::vector<WndtrbDataT> wndtrb;
      std::vector<Wt3tDataT> wt3t;
      std::vector<Wt3t1DataT> wt3t1;
      std::vector<Wt3p1DataT> wt3p1;
      std::vector<Wt4tDataT> wt4t;
      std::vector<Pv1eDataT> pv1e;
      std::vector<ReecaDataT> reeca;
      std::vector<ReeccDataT> reecc;
      std::vector<ReecdDataT> reecd;
      std::vector<ReeceDataT> reece;
      std::vector<WtgwgoaDataT> wtgwgoa;
      std::vector<Lcfb1DataT> lcfb1;
      std::vector<Lcfb1ptiDataT> lcfb1pti;
      std::vector<Pauxss1aDataT> pauxss1a;
      std::vector<Pf1DataT> pf1;
      std::vector<Pf2DataT> pf2;
      std::vector<RepcbDataT> repcb;
      std::vector<RepccDataT> repcc;
      std::vector<RepcdDataT> repcd;
      std::vector<Repcgfmc1DataT> repcgfmc1;
      std::vector<Var1DataT> var1;
      std::vector<Var2DataT> var2;
      std::vector<Bbgov1DataT> bbgov1;
      std::vector<BpaggDataT> bpagg;
      std::vector<BpaghDataT> bpagh;
      std::vector<BpagstaDataT> bpagsta;
      std::vector<BpagstbDataT> bpagstb;
      std::vector<BpagstcDataT> bpagstc;
      std::vector<BpagwtwDataT> bpagwtw;
      std::vector<Ccbt1DataT> ccbt1;
      std::vector<CrcmgvDataT> crcmgv;
      std::vector<DegovDataT> degov;
      std::vector<Degov1DataT> degov1;
      std::vector<G2wsccDataT> g2wscc;
      std::vector<Gast2aDataT> gast2a;
      std::vector<Gast2aairDataT> gast2aair;
      std::vector<GastdDataT> gastd;
      std::vector<GastgeDataT> gastge;
      std::vector<GastwdDataT> gastwd;
      std::vector<GastwdairDataT> gastwdair;
      std::vector<Ggov1DataT> ggov1;
      std::vector<Ggov2DataT> ggov2;
      std::vector<Ggov3DataT> ggov3;
      std::vector<GpwsccDataT> gpwscc;
      std::vector<H6bDataT> h6b;
      std::vector<H6eDataT> h6e;
      std::vector<HrsgsimpleDataT> hrsgsimple;
      std::vector<Hyg3DataT> hyg3;
      std::vector<Hygov2DataT> hygov2;
      std::vector<Hygov4DataT> hygov4;
      std::vector<HygovdDataT> hygovd;
      std::vector<HygovrDataT> hygovr;
      std::vector<Ieeeg1DataT> ieeeg1;
      std::vector<Ieeeg1pidDataT> ieeeg1pid;
      std::vector<Ieeeg2DataT> ieeeg2;
      std::vector<Ieeeg3DataT> ieeeg3;
      std::vector<Ieeeg3geDataT> ieeeg3ge;
      std::vector<IeesgoDataT> ieesgo;
      std::vector<IeesgodDataT> ieesgod;
      std::vector<Isogov1DataT> isogov1;
      std::vector<PidgovDataT> pidgov;
      std::vector<Tgov1dDataT> tgov1d;
      std::vector<Tgov2DataT> tgov2;
      std::vector<Tgov3DataT> tgov3;
      std::vector<Tgov5DataT> tgov5;
      std::vector<TurcztDataT> turczt;
      std::vector<UcbgtDataT> ucbgt;
      std::vector<UccpssDataT> uccpss;
      std::vector<UhrsgDataT> uhrsg;
      std::vector<Urgs3tDataT> urgs3t;
      std::vector<W2301DataT> w2301;
      std::vector<WehgovDataT> wehgov;
      std::vector<WesgovDataT> wesgov;
      std::vector<WpidhyDataT> wpidhy;
      std::vector<WshyddDataT> wshydd;
      std::vector<WshygpDataT> wshygp;
      std::vector<Wsieg1DataT> wsieg1;
      std::vector<Ac10cDataT> ac10c;
      std::vector<Ac11cDataT> ac11c;
      std::vector<Ac1cDataT> ac1c;
      std::vector<Ac2cDataT> ac2c;
      std::vector<Ac3cDataT> ac3c;
      std::vector<Ac4cDataT> ac4c;
      std::vector<Ac5cDataT> ac5c;
      std::vector<Ac6cDataT> ac6c;
      std::vector<Ac7cDataT> ac7c;
      std::vector<Ac8bDataT> ac8b;
      std::vector<Ac8cDataT> ac8c;
      std::vector<Ac9cDataT> ac9c;
      std::vector<Bbsex1DataT> bbsex1;
      std::vector<BpaeaDataT> bpaea;
      std::vector<BpaebDataT> bpaeb;
      std::vector<BpaecDataT> bpaec;
      std::vector<BpaedDataT> bpaed;
      std::vector<BpaefDataT> bpaef;
      std::vector<BpaegDataT> bpaeg;
      std::vector<BpaejDataT> bpaej;
      std::vector<BpaekDataT> bpaek;
      std::vector<BpafaDataT> bpafa;
      std::vector<BpafbDataT> bpafb;
      std::vector<BpafcDataT> bpafc;
      std::vector<BpafdDataT> bpafd;
      std::vector<BpafeDataT> bpafe;
      std::vector<BpaffDataT> bpaff;
      std::vector<BpafgDataT> bpafg;
      std::vector<BpafhDataT> bpafh;
      std::vector<BpafjDataT> bpafj;
      std::vector<BpafkDataT> bpafk;
      std::vector<BpaflDataT> bpafl;
      std::vector<CelinDataT> celin;
      std::vector<Dc1cDataT> dc1c;
      std::vector<Dc2cDataT> dc2c;
      std::vector<Dc4cDataT> dc4c;
      std::vector<Emac1tDataT> emac1t;
      std::vector<Esac1aDataT> esac1a;
      std::vector<Esac2aDataT> esac2a;
      std::vector<Esac3aDataT> esac3a;
      std::vector<Esac4aDataT> esac4a;
      std::vector<Esac5aDataT> esac5a;
      std::vector<Esac6aDataT> esac6a;
      std::vector<Esac7bDataT> esac7b;
      std::vector<Esac8bDataT> esac8b;
      std::vector<Esac8bgeDataT> esac8bge;
      std::vector<Esdc2aDataT> esdc2a;
      std::vector<Esdc3aDataT> esdc3a;
      std::vector<Esdc4bDataT> esdc4b;
      std::vector<Esst1aDataT> esst1a;
      std::vector<Esst2aDataT> esst2a;
      std::vector<Esst3aDataT> esst3a;
      std::vector<Esst4bDataT> esst4b;
      std::vector<Esst5bDataT> esst5b;
      std::vector<Esst6bDataT> esst6b;
      std::vector<Esst7bDataT> esst7b;
      std::vector<EsurryDataT> esurry;
      std::vector<Ex2000DataT> ex2000;
      std::vector<Exac1DataT> exac1;
      std::vector<Exac1aDataT> exac1a;
      std::vector<Exac1mDataT> exac1m;
      std::vector<Exac2DataT> exac2;
      std::vector<Exac3DataT> exac3;
      std::vector<Exac3aDataT> exac3a;
      std::vector<Exac4DataT> exac4;
      std::vector<Exac6aDataT> exac6a;
      std::vector<Exac8bDataT> exac8b;
      std::vector<ExbasDataT> exbas;
      std::vector<ExbbcDataT> exbbc;
      std::vector<Exdc1DataT> exdc1;
      std::vector<Exdc2aDataT> exdc2a;
      std::vector<Exdc2geDataT> exdc2ge;
      std::vector<Exdc2ptiDataT> exdc2pti;
      std::vector<Exdc4DataT> exdc4;
      std::vector<ExeliDataT> exeli;
      std::vector<ExivoDataT> exivo;
      std::vector<Expic1DataT> expic1;
      std::vector<Exst1geDataT> exst1ge;
      std::vector<Exst1ptiDataT> exst1pti;
      std::vector<Exst2DataT> exst2;
      std::vector<Exst2aDataT> exst2a;
      std::vector<Exst3DataT> exst3;
      std::vector<Exst3aDataT> exst3a;
      std::vector<Exst4bDataT> exst4b;
      std::vector<Ieeet2DataT> ieeet2;
      std::vector<Ieeet3DataT> ieeet3;
      std::vector<Ieeet4DataT> ieeet4;
      std::vector<Ieeet5DataT> ieeet5;
      std::vector<Ieeex1DataT> ieeex1;
      std::vector<Ieeex2DataT> ieeex2;
      std::vector<Ieeex3DataT> ieeex3;
      std::vector<Ieeex4DataT> ieeex4;
      std::vector<Ieet1aDataT> ieet1a;
      std::vector<Ieet1bDataT> ieet1b;
      std::vector<Ieet5aDataT> ieet5a;
      std::vector<Ieex2aDataT> ieex2a;
      std::vector<IvoexDataT> ivoex;
      std::vector<MexsDataT> mexs;
      std::vector<RexsDataT> rexs;
      std::vector<Rexsy1DataT> rexsy1;
      std::vector<RexsysDataT> rexsys;
      std::vector<SexsgeDataT> sexsge;
      std::vector<St10cDataT> st10c;
      std::vector<St1cDataT> st1c;
      std::vector<St2cDataT> st2c;
      std::vector<St3cDataT> st3c;
      std::vector<St4cDataT> st4c;
      std::vector<St5cDataT> st5c;
      std::vector<St6cDataT> st6c;
      std::vector<St6cptiDataT> st6cpti;
      std::vector<St7cDataT> st7c;
      std::vector<St8cDataT> st8c;
      std::vector<St9cDataT> st9c;
      std::vector<TexsDataT> texs;
      std::vector<Urst5tDataT> urst5t;
      std::vector<Basoel2DataT> basoel2;
      std::vector<BpasfDataT> bpasf;
      std::vector<Iee2stDataT> iee2st;
      std::vector<IvostDataT> ivost;
      std::vector<Maxex1DataT> maxex1;
      std::vector<Maxex2DataT> maxex2;
      std::vector<Mnlex1DataT> mnlex1;
      std::vector<Mnlex2DataT> mnlex2;
      std::vector<Mnlex3DataT> mnlex3;
      std::vector<Oel1DataT> oel1;
      std::vector<Oel1bDataT> oel1b;
      std::vector<Oel2cDataT> oel2c;
      std::vector<Oel3cDataT> oel3c;
      std::vector<Oel4cDataT> oel4c;
      std::vector<Oel5cDataT> oel5c;
      std::vector<PfqrgDataT> pfqrg;
      std::vector<Pss1aDataT> pss1a;
      std::vector<Pss2aDataT> pss2a;
      std::vector<Pss2bDataT> pss2b;
      std::vector<Pss2cDataT> pss2c;
      std::vector<Pss3bDataT> pss3b;
      std::vector<Pss3cDataT> pss3c;
      std::vector<Pss4bDataT> pss4b;
      std::vector<Pss4cDataT> pss4c;
      std::vector<Pss5cDataT> pss5c;
      std::vector<Pss6cDataT> pss6c;
      std::vector<Pss7cDataT> pss7c;
      std::vector<PsssbDataT> psssb;
      std::vector<PssshDataT> psssh;
      std::vector<Ptist1DataT> ptist1;
      std::vector<Ptist3DataT> ptist3;
      std::vector<Scl1cDataT> scl1c;
      std::vector<Scl2cDataT> scl2c;
      std::vector<St2cutDataT> st2cut;
      std::vector<Stab1DataT> stab1;
      std::vector<Stab2aDataT> stab2a;
      std::vector<Stab3DataT> stab3;
      std::vector<Stab4DataT> stab4;
      std::vector<StbsvcDataT> stbsvc;
      std::vector<Uel1DataT> uel1;
      std::vector<Uel2DataT> uel2;
      std::vector<Uel2cDataT> uel2c;
      std::vector<WsccstDataT> wsccst;
      std::vector<GenPwFluxDecayDataT> genpwfluxdecay;
      std::vector<GenPwTwoAxisDataT> genpwtwoaxis;
      std::vector<GenqecDataT> genqec;
      std::vector<GenqejDataT> genqej;
      std::vector<GenroeDataT> genroe;
      std::vector<GensaeDataT> gensae;
      std::vector<GentpfDataT> gentpf;
      std::vector<GentpjDataT> gentpj;
      std::vector<GentraDataT> gentra;
      std::vector<BpainductionmotoriDataT> bpainductionmotori;
      std::vector<BpatypelaDataT> bpatypela;
      std::vector<BpatypelbDataT> bpatypelb;
      std::vector<Cim5DataT> cim5;
      std::vector<Cim5ptrDataT> cim5ptr;
      std::vector<Cim6DataT> cim6;
      std::vector<Cimtr2DataT> cimtr2;
      std::vector<CimwDataT> cimw;
      std::vector<CmldDataT> cmld;
      std::vector<CmpldwDataT> cmpldw;
      std::vector<CmpldwnfDataT> cmpldwnf;
      std::vector<DlightDataT> dlight;
      std::vector<ExtlDataT> extl;
      std::vector<IeelDataT> ieel;
      std::vector<Indmot1pDataT> indmot1p;
      std::vector<Indmot1pptrDataT> indmot1pptr;
      std::vector<Indmot3paDataT> indmot3pa;
      std::vector<Ld1pacDataT> ld1pac;
      std::vector<LdelecDataT> ldelec;
      std::vector<Ldev1DataT> ldev1;
      std::vector<LdfrDataT> ldfr;
      std::vector<LdvfdaDataT> ldvfda;
      std::vector<Motor1DataT> motor1;
      std::vector<MotorcDataT> motorc;
      std::vector<MotorcmpDataT> motorcmp;
      std::vector<MotorwDataT> motorw;
      std::vector<MotorxDataT> motorx;
      std::vector<Perc1DataT> perc1;
      std::vector<Perc2DataT> perc2;
      std::vector<WsccDataT> wscc;
      std::vector<SignalDataT>       signal;          ///< Signal connectors

      /// Subsystem ID, unique in the hierarchy; empty for the top system
      std::string id;

      /// Hierarchy level: 0 for the top system, parent level + 1 for a subsystem
      IdxT level{0};

      /// Hierarchical subsystems; devices may use buses of this system and
      /// its ancestors. System bases must match this system's.
      std::vector<SystemModelData> subsystems;
    };

    /// Visit corresponding device vectors in the same order in each system.
    template <typename Visit, typename... Systems>
    void visitDeviceData(Visit&& visit, Systems&... systems)
    {
      visit(BRANCH_MANIFEST, systems.branch...);
      visit(Converter::REGCA_MANIFEST, systems.regca...);
      visit(Controller::REECB_MANIFEST, systems.reecb...);
      visit(Controller::REPCA_MANIFEST, systems.repca...);
      visit(GENROU_MANIFEST, systems.genrou...);
      visit(GENSAL_MANIFEST, systems.gensal...);
      visit(GENCLASSICAL_MANIFEST, systems.genclassical...);
      visit(LOADZ_MANIFEST, systems.loadz...);
      visit(LOADZIP_MANIFEST, systems.loadzip...);
      visit(Governor::TGOV1_MANIFEST, systems.gov...);
      visit(Exciter::ESDC1A_MANIFEST, systems.esdc1a...);
      visit(Governor::GASTPTI_MANIFEST, systems.gastpti...);
      visit(Governor::HYGOV_MANIFEST, systems.hygov...);
      visit(Exciter::IEEET1_MANIFEST, systems.exciter...);
      visit(Exciter::SCRX_MANIFEST, systems.scrx...);
      visit(Exciter::SEXSPTI_MANIFEST, systems.sexspti...);
      visit(Stabilizer::IEEEST_MANIFEST, systems.stabilizer...);
      visit(Converter::CBEST_MANIFEST, systems.cbest...);
      visit(Converter::CHSVCT_MANIFEST, systems.chsvct...);
      visit(Converter::CIMTR1_MANIFEST, systems.cimtr1...);
      visit(Converter::CIMTR3_MANIFEST, systems.cimtr3...);
      visit(Converter::CSTATT_MANIFEST, systems.cstatt...);
      visit(Converter::CSVGN1_MANIFEST, systems.csvgn1...);
      visit(Converter::CSVGN3_MANIFEST, systems.csvgn3...);
      visit(Converter::CSVGN5_MANIFEST, systems.csvgn5...);
      visit(Converter::CSVGN6_MANIFEST, systems.csvgn6...);
      visit(Converter::DERA_MANIFEST, systems.dera...);
      visit(Converter::DGPV_MANIFEST, systems.dgpv...);
      visit(Converter::GENIND_MANIFEST, systems.genind...);
      visit(Converter::GENWRI_MANIFEST, systems.genwri...);
      visit(Converter::GEWTG_MANIFEST, systems.gewtg...);
      visit(Converter::PV1G_MANIFEST, systems.pv1g...);
      visit(Converter::PVD1_MANIFEST, systems.pvd1...);
      visit(Converter::REGCB_MANIFEST, systems.regcb...);
      visit(Converter::REGCC_MANIFEST, systems.regcc...);
      visit(Converter::REGFMA1_MANIFEST, systems.regfma1...);
      visit(Converter::REGFMB1_MANIFEST, systems.regfmb1...);
      visit(Converter::REGFMC1_MANIFEST, systems.regfmc1...);
      visit(Converter::STCON_MANIFEST, systems.stcon...);
      visit(Converter::SVCWSC_MANIFEST, systems.svcwsc...);
      visit(Converter::SVSMO1_MANIFEST, systems.svsmo1...);
      visit(Converter::SVSMO3_MANIFEST, systems.svsmo3...);
      visit(Converter::VHVDC1_MANIFEST, systems.vhvdc1...);
      visit(Converter::VHVDC2_MANIFEST, systems.vhvdc2...);
      visit(Converter::VSCDCT_MANIFEST, systems.vscdct...);
      visit(Converter::VWSCC_MANIFEST, systems.vwscc...);
      visit(Converter::WT1G_MANIFEST, systems.wt1g...);
      visit(Converter::WT1G1_MANIFEST, systems.wt1g1...);
      visit(Converter::WT2G_MANIFEST, systems.wt2g...);
      visit(Converter::WT2G1_MANIFEST, systems.wt2g1...);
      visit(Converter::WT3G_MANIFEST, systems.wt3g...);
      visit(Converter::WT3G1_MANIFEST, systems.wt3g1...);
      visit(Converter::WT3G2_MANIFEST, systems.wt3g2...);
      visit(Converter::WT4G_MANIFEST, systems.wt4g...);
      visit(Converter::WT4G1_MANIFEST, systems.wt4g1...);
      visit(Governor::WTDTA1_MANIFEST, systems.wtdta1...);
      visit(Governor::WTGTA_MANIFEST, systems.wtgta...);
      visit(Governor::WTGTB_MANIFEST, systems.wtgtb...);
      visit(Controller::WTGARA_MANIFEST, systems.wtgara...);
      visit(Controller::WTGTRQA_MANIFEST, systems.wtgtrqa...);
      visit(Controller::WTGPTA_MANIFEST, systems.wtgpta...);
      visit(Controller::WTGPTB_MANIFEST, systems.wtgptb...);
      visit(Controller::WT2E_MANIFEST, systems.wt2e...);
      visit(Controller::WT2E1_MANIFEST, systems.wt2e1...);
      visit(Governor::WT1T_MANIFEST, systems.wt1t...);
      visit(Governor::WT12T1_MANIFEST, systems.wt12t1...);
      visit(Controller::WT2P_MANIFEST, systems.wt2p...);
      visit(Controller::WT12A1_MANIFEST, systems.wt12a1...);
      visit(Controller::WT3E1_MANIFEST, systems.wt3e1...);
      visit(Controller::WT4E_MANIFEST, systems.wt4e...);
      visit(Controller::WT4E1_MANIFEST, systems.wt4e1...);
      visit(Controller::EXWTG1_MANIFEST, systems.exwtg1...);
      visit(Controller::EXWTGE_MANIFEST, systems.exwtge...);
      visit(Controller::EWTGFC_MANIFEST, systems.ewtgfc...);
      visit(Governor::WNDTGE_MANIFEST, systems.wndtge...);
      visit(Governor::WNDTRB_MANIFEST, systems.wndtrb...);
      visit(Governor::WT3T_MANIFEST, systems.wt3t...);
      visit(Governor::WT3T1_MANIFEST, systems.wt3t1...);
      visit(Controller::WT3P1_MANIFEST, systems.wt3p1...);
      visit(Governor::WT4T_MANIFEST, systems.wt4t...);
      visit(Controller::PV1E_MANIFEST, systems.pv1e...);
      visit(Controller::REECA_MANIFEST, systems.reeca...);
      visit(Controller::REECC_MANIFEST, systems.reecc...);
      visit(Controller::REECD_MANIFEST, systems.reecd...);
      visit(Controller::REECE_MANIFEST, systems.reece...);
      visit(Controller::WTGWGOA_MANIFEST, systems.wtgwgoa...);
      visit(Controller::LCFB1_MANIFEST, systems.lcfb1...);
      visit(Controller::LCFB1PTI_MANIFEST, systems.lcfb1pti...);
      visit(Controller::PAUXSS1A_MANIFEST, systems.pauxss1a...);
      visit(Controller::PF1_MANIFEST, systems.pf1...);
      visit(Controller::PF2_MANIFEST, systems.pf2...);
      visit(Controller::REPCB_MANIFEST, systems.repcb...);
      visit(Controller::REPCC_MANIFEST, systems.repcc...);
      visit(Controller::REPCD_MANIFEST, systems.repcd...);
      visit(Controller::REPCGFMC1_MANIFEST, systems.repcgfmc1...);
      visit(Controller::VAR1_MANIFEST, systems.var1...);
      visit(Controller::VAR2_MANIFEST, systems.var2...);
      visit(Governor::BBGOV1_MANIFEST, systems.bbgov1...);
      visit(Governor::BPAGG_MANIFEST, systems.bpagg...);
      visit(Governor::BPAGH_MANIFEST, systems.bpagh...);
      visit(Governor::BPAGSTA_MANIFEST, systems.bpagsta...);
      visit(Governor::BPAGSTB_MANIFEST, systems.bpagstb...);
      visit(Governor::BPAGSTC_MANIFEST, systems.bpagstc...);
      visit(Governor::BPAGWTW_MANIFEST, systems.bpagwtw...);
      visit(Governor::CCBT1_MANIFEST, systems.ccbt1...);
      visit(Governor::CRCMGV_MANIFEST, systems.crcmgv...);
      visit(Governor::DEGOV_MANIFEST, systems.degov...);
      visit(Governor::DEGOV1_MANIFEST, systems.degov1...);
      visit(Governor::G2WSCC_MANIFEST, systems.g2wscc...);
      visit(Governor::GAST2A_MANIFEST, systems.gast2a...);
      visit(Governor::GAST2AAIR_MANIFEST, systems.gast2aair...);
      visit(Governor::GASTD_MANIFEST, systems.gastd...);
      visit(Governor::GASTGE_MANIFEST, systems.gastge...);
      visit(Governor::GASTWD_MANIFEST, systems.gastwd...);
      visit(Governor::GASTWDAIR_MANIFEST, systems.gastwdair...);
      visit(Governor::GGOV1_MANIFEST, systems.ggov1...);
      visit(Governor::GGOV2_MANIFEST, systems.ggov2...);
      visit(Governor::GGOV3_MANIFEST, systems.ggov3...);
      visit(Governor::GPWSCC_MANIFEST, systems.gpwscc...);
      visit(Governor::H6B_MANIFEST, systems.h6b...);
      visit(Governor::H6E_MANIFEST, systems.h6e...);
      visit(Governor::HRSGSIMPLE_MANIFEST, systems.hrsgsimple...);
      visit(Governor::HYG3_MANIFEST, systems.hyg3...);
      visit(Governor::HYGOV2_MANIFEST, systems.hygov2...);
      visit(Governor::HYGOV4_MANIFEST, systems.hygov4...);
      visit(Governor::HYGOVD_MANIFEST, systems.hygovd...);
      visit(Governor::HYGOVR_MANIFEST, systems.hygovr...);
      visit(Governor::IEEEG1_MANIFEST, systems.ieeeg1...);
      visit(Governor::IEEEG1PID_MANIFEST, systems.ieeeg1pid...);
      visit(Governor::IEEEG2_MANIFEST, systems.ieeeg2...);
      visit(Governor::IEEEG3_MANIFEST, systems.ieeeg3...);
      visit(Governor::IEEEG3GE_MANIFEST, systems.ieeeg3ge...);
      visit(Governor::IEESGO_MANIFEST, systems.ieesgo...);
      visit(Governor::IEESGOD_MANIFEST, systems.ieesgod...);
      visit(Governor::ISOGOV1_MANIFEST, systems.isogov1...);
      visit(Governor::PIDGOV_MANIFEST, systems.pidgov...);
      visit(Governor::TGOV1D_MANIFEST, systems.tgov1d...);
      visit(Governor::TGOV2_MANIFEST, systems.tgov2...);
      visit(Governor::TGOV3_MANIFEST, systems.tgov3...);
      visit(Governor::TGOV5_MANIFEST, systems.tgov5...);
      visit(Governor::TURCZT_MANIFEST, systems.turczt...);
      visit(Governor::UCBGT_MANIFEST, systems.ucbgt...);
      visit(Governor::UCCPSS_MANIFEST, systems.uccpss...);
      visit(Governor::UHRSG_MANIFEST, systems.uhrsg...);
      visit(Governor::URGS3T_MANIFEST, systems.urgs3t...);
      visit(Governor::W2301_MANIFEST, systems.w2301...);
      visit(Governor::WEHGOV_MANIFEST, systems.wehgov...);
      visit(Governor::WESGOV_MANIFEST, systems.wesgov...);
      visit(Governor::WPIDHY_MANIFEST, systems.wpidhy...);
      visit(Governor::WSHYDD_MANIFEST, systems.wshydd...);
      visit(Governor::WSHYGP_MANIFEST, systems.wshygp...);
      visit(Governor::WSIEG1_MANIFEST, systems.wsieg1...);
      visit(Exciter::AC10C_MANIFEST, systems.ac10c...);
      visit(Exciter::AC11C_MANIFEST, systems.ac11c...);
      visit(Exciter::AC1C_MANIFEST, systems.ac1c...);
      visit(Exciter::AC2C_MANIFEST, systems.ac2c...);
      visit(Exciter::AC3C_MANIFEST, systems.ac3c...);
      visit(Exciter::AC4C_MANIFEST, systems.ac4c...);
      visit(Exciter::AC5C_MANIFEST, systems.ac5c...);
      visit(Exciter::AC6C_MANIFEST, systems.ac6c...);
      visit(Exciter::AC7C_MANIFEST, systems.ac7c...);
      visit(Exciter::AC8B_MANIFEST, systems.ac8b...);
      visit(Exciter::AC8C_MANIFEST, systems.ac8c...);
      visit(Exciter::AC9C_MANIFEST, systems.ac9c...);
      visit(Exciter::BBSEX1_MANIFEST, systems.bbsex1...);
      visit(Exciter::BPAEA_MANIFEST, systems.bpaea...);
      visit(Exciter::BPAEB_MANIFEST, systems.bpaeb...);
      visit(Exciter::BPAEC_MANIFEST, systems.bpaec...);
      visit(Exciter::BPAED_MANIFEST, systems.bpaed...);
      visit(Exciter::BPAEF_MANIFEST, systems.bpaef...);
      visit(Exciter::BPAEG_MANIFEST, systems.bpaeg...);
      visit(Exciter::BPAEJ_MANIFEST, systems.bpaej...);
      visit(Exciter::BPAEK_MANIFEST, systems.bpaek...);
      visit(Exciter::BPAFA_MANIFEST, systems.bpafa...);
      visit(Exciter::BPAFB_MANIFEST, systems.bpafb...);
      visit(Exciter::BPAFC_MANIFEST, systems.bpafc...);
      visit(Exciter::BPAFD_MANIFEST, systems.bpafd...);
      visit(Exciter::BPAFE_MANIFEST, systems.bpafe...);
      visit(Exciter::BPAFF_MANIFEST, systems.bpaff...);
      visit(Exciter::BPAFG_MANIFEST, systems.bpafg...);
      visit(Exciter::BPAFH_MANIFEST, systems.bpafh...);
      visit(Exciter::BPAFJ_MANIFEST, systems.bpafj...);
      visit(Exciter::BPAFK_MANIFEST, systems.bpafk...);
      visit(Exciter::BPAFL_MANIFEST, systems.bpafl...);
      visit(Exciter::CELIN_MANIFEST, systems.celin...);
      visit(Exciter::DC1C_MANIFEST, systems.dc1c...);
      visit(Exciter::DC2C_MANIFEST, systems.dc2c...);
      visit(Exciter::DC4C_MANIFEST, systems.dc4c...);
      visit(Exciter::EMAC1T_MANIFEST, systems.emac1t...);
      visit(Exciter::ESAC1A_MANIFEST, systems.esac1a...);
      visit(Exciter::ESAC2A_MANIFEST, systems.esac2a...);
      visit(Exciter::ESAC3A_MANIFEST, systems.esac3a...);
      visit(Exciter::ESAC4A_MANIFEST, systems.esac4a...);
      visit(Exciter::ESAC5A_MANIFEST, systems.esac5a...);
      visit(Exciter::ESAC6A_MANIFEST, systems.esac6a...);
      visit(Exciter::ESAC7B_MANIFEST, systems.esac7b...);
      visit(Exciter::ESAC8B_MANIFEST, systems.esac8b...);
      visit(Exciter::ESAC8BGE_MANIFEST, systems.esac8bge...);
      visit(Exciter::ESDC2A_MANIFEST, systems.esdc2a...);
      visit(Exciter::ESDC3A_MANIFEST, systems.esdc3a...);
      visit(Exciter::ESDC4B_MANIFEST, systems.esdc4b...);
      visit(Exciter::ESST1A_MANIFEST, systems.esst1a...);
      visit(Exciter::ESST2A_MANIFEST, systems.esst2a...);
      visit(Exciter::ESST3A_MANIFEST, systems.esst3a...);
      visit(Exciter::ESST4B_MANIFEST, systems.esst4b...);
      visit(Exciter::ESST5B_MANIFEST, systems.esst5b...);
      visit(Exciter::ESST6B_MANIFEST, systems.esst6b...);
      visit(Exciter::ESST7B_MANIFEST, systems.esst7b...);
      visit(Exciter::ESURRY_MANIFEST, systems.esurry...);
      visit(Exciter::EX2000_MANIFEST, systems.ex2000...);
      visit(Exciter::EXAC1_MANIFEST, systems.exac1...);
      visit(Exciter::EXAC1A_MANIFEST, systems.exac1a...);
      visit(Exciter::EXAC1M_MANIFEST, systems.exac1m...);
      visit(Exciter::EXAC2_MANIFEST, systems.exac2...);
      visit(Exciter::EXAC3_MANIFEST, systems.exac3...);
      visit(Exciter::EXAC3A_MANIFEST, systems.exac3a...);
      visit(Exciter::EXAC4_MANIFEST, systems.exac4...);
      visit(Exciter::EXAC6A_MANIFEST, systems.exac6a...);
      visit(Exciter::EXAC8B_MANIFEST, systems.exac8b...);
      visit(Exciter::EXBAS_MANIFEST, systems.exbas...);
      visit(Exciter::EXBBC_MANIFEST, systems.exbbc...);
      visit(Exciter::EXDC1_MANIFEST, systems.exdc1...);
      visit(Exciter::EXDC2A_MANIFEST, systems.exdc2a...);
      visit(Exciter::EXDC2GE_MANIFEST, systems.exdc2ge...);
      visit(Exciter::EXDC2PTI_MANIFEST, systems.exdc2pti...);
      visit(Exciter::EXDC4_MANIFEST, systems.exdc4...);
      visit(Exciter::EXELI_MANIFEST, systems.exeli...);
      visit(Exciter::EXIVO_MANIFEST, systems.exivo...);
      visit(Exciter::EXPIC1_MANIFEST, systems.expic1...);
      visit(Exciter::EXST1GE_MANIFEST, systems.exst1ge...);
      visit(Exciter::EXST1PTI_MANIFEST, systems.exst1pti...);
      visit(Exciter::EXST2_MANIFEST, systems.exst2...);
      visit(Exciter::EXST2A_MANIFEST, systems.exst2a...);
      visit(Exciter::EXST3_MANIFEST, systems.exst3...);
      visit(Exciter::EXST3A_MANIFEST, systems.exst3a...);
      visit(Exciter::EXST4B_MANIFEST, systems.exst4b...);
      visit(Exciter::IEEET2_MANIFEST, systems.ieeet2...);
      visit(Exciter::IEEET3_MANIFEST, systems.ieeet3...);
      visit(Exciter::IEEET4_MANIFEST, systems.ieeet4...);
      visit(Exciter::IEEET5_MANIFEST, systems.ieeet5...);
      visit(Exciter::IEEEX1_MANIFEST, systems.ieeex1...);
      visit(Exciter::IEEEX2_MANIFEST, systems.ieeex2...);
      visit(Exciter::IEEEX3_MANIFEST, systems.ieeex3...);
      visit(Exciter::IEEEX4_MANIFEST, systems.ieeex4...);
      visit(Exciter::IEET1A_MANIFEST, systems.ieet1a...);
      visit(Exciter::IEET1B_MANIFEST, systems.ieet1b...);
      visit(Exciter::IEET5A_MANIFEST, systems.ieet5a...);
      visit(Exciter::IEEX2A_MANIFEST, systems.ieex2a...);
      visit(Exciter::IVOEX_MANIFEST, systems.ivoex...);
      visit(Exciter::MEXS_MANIFEST, systems.mexs...);
      visit(Exciter::REXS_MANIFEST, systems.rexs...);
      visit(Exciter::REXSY1_MANIFEST, systems.rexsy1...);
      visit(Exciter::REXSYS_MANIFEST, systems.rexsys...);
      visit(Exciter::SEXSGE_MANIFEST, systems.sexsge...);
      visit(Exciter::ST10C_MANIFEST, systems.st10c...);
      visit(Exciter::ST1C_MANIFEST, systems.st1c...);
      visit(Exciter::ST2C_MANIFEST, systems.st2c...);
      visit(Exciter::ST3C_MANIFEST, systems.st3c...);
      visit(Exciter::ST4C_MANIFEST, systems.st4c...);
      visit(Exciter::ST5C_MANIFEST, systems.st5c...);
      visit(Exciter::ST6C_MANIFEST, systems.st6c...);
      visit(Exciter::ST6CPTI_MANIFEST, systems.st6cpti...);
      visit(Exciter::ST7C_MANIFEST, systems.st7c...);
      visit(Exciter::ST8C_MANIFEST, systems.st8c...);
      visit(Exciter::ST9C_MANIFEST, systems.st9c...);
      visit(Exciter::TEXS_MANIFEST, systems.texs...);
      visit(Exciter::URST5T_MANIFEST, systems.urst5t...);
      visit(Controller::BASOEL2_MANIFEST, systems.basoel2...);
      visit(Stabilizer::BPASF_MANIFEST, systems.bpasf...);
      visit(Stabilizer::IEE2ST_MANIFEST, systems.iee2st...);
      visit(Stabilizer::IVOST_MANIFEST, systems.ivost...);
      visit(Controller::MAXEX1_MANIFEST, systems.maxex1...);
      visit(Controller::MAXEX2_MANIFEST, systems.maxex2...);
      visit(Controller::MNLEX1_MANIFEST, systems.mnlex1...);
      visit(Controller::MNLEX2_MANIFEST, systems.mnlex2...);
      visit(Controller::MNLEX3_MANIFEST, systems.mnlex3...);
      visit(Controller::OEL1_MANIFEST, systems.oel1...);
      visit(Controller::OEL1B_MANIFEST, systems.oel1b...);
      visit(Controller::OEL2C_MANIFEST, systems.oel2c...);
      visit(Controller::OEL3C_MANIFEST, systems.oel3c...);
      visit(Controller::OEL4C_MANIFEST, systems.oel4c...);
      visit(Controller::OEL5C_MANIFEST, systems.oel5c...);
      visit(Stabilizer::PFQRG_MANIFEST, systems.pfqrg...);
      visit(Stabilizer::PSS1A_MANIFEST, systems.pss1a...);
      visit(Stabilizer::PSS2A_MANIFEST, systems.pss2a...);
      visit(Stabilizer::PSS2B_MANIFEST, systems.pss2b...);
      visit(Stabilizer::PSS2C_MANIFEST, systems.pss2c...);
      visit(Stabilizer::PSS3B_MANIFEST, systems.pss3b...);
      visit(Stabilizer::PSS3C_MANIFEST, systems.pss3c...);
      visit(Stabilizer::PSS4B_MANIFEST, systems.pss4b...);
      visit(Stabilizer::PSS4C_MANIFEST, systems.pss4c...);
      visit(Stabilizer::PSS5C_MANIFEST, systems.pss5c...);
      visit(Stabilizer::PSS6C_MANIFEST, systems.pss6c...);
      visit(Stabilizer::PSS7C_MANIFEST, systems.pss7c...);
      visit(Stabilizer::PSSSB_MANIFEST, systems.psssb...);
      visit(Stabilizer::PSSSH_MANIFEST, systems.psssh...);
      visit(Stabilizer::PTIST1_MANIFEST, systems.ptist1...);
      visit(Stabilizer::PTIST3_MANIFEST, systems.ptist3...);
      visit(Controller::SCL1C_MANIFEST, systems.scl1c...);
      visit(Controller::SCL2C_MANIFEST, systems.scl2c...);
      visit(Stabilizer::ST2CUT_MANIFEST, systems.st2cut...);
      visit(Stabilizer::STAB1_MANIFEST, systems.stab1...);
      visit(Stabilizer::STAB2A_MANIFEST, systems.stab2a...);
      visit(Stabilizer::STAB3_MANIFEST, systems.stab3...);
      visit(Stabilizer::STAB4_MANIFEST, systems.stab4...);
      visit(Stabilizer::STBSVC_MANIFEST, systems.stbsvc...);
      visit(Controller::UEL1_MANIFEST, systems.uel1...);
      visit(Controller::UEL2_MANIFEST, systems.uel2...);
      visit(Controller::UEL2C_MANIFEST, systems.uel2c...);
      visit(Stabilizer::WSCCST_MANIFEST, systems.wsccst...);
      visit(GENPWFLUXDECAY_MANIFEST, systems.genpwfluxdecay...);
      visit(GENPWTWOAXIS_MANIFEST, systems.genpwtwoaxis...);
      visit(GENQEC_MANIFEST, systems.genqec...);
      visit(GENQEJ_MANIFEST, systems.genqej...);
      visit(GENROE_MANIFEST, systems.genroe...);
      visit(GENSAE_MANIFEST, systems.gensae...);
      visit(GENTPF_MANIFEST, systems.gentpf...);
      visit(GENTPJ_MANIFEST, systems.gentpj...);
      visit(GENTRA_MANIFEST, systems.gentra...);
      visit(BPAINDUCTIONMOTORI_MANIFEST, systems.bpainductionmotori...);
      visit(BPATYPELA_MANIFEST, systems.bpatypela...);
      visit(BPATYPELB_MANIFEST, systems.bpatypelb...);
      visit(CIM5_MANIFEST, systems.cim5...);
      visit(CIM5PTR_MANIFEST, systems.cim5ptr...);
      visit(CIM6_MANIFEST, systems.cim6...);
      visit(CIMTR2_MANIFEST, systems.cimtr2...);
      visit(CIMW_MANIFEST, systems.cimw...);
      visit(CMLD_MANIFEST, systems.cmld...);
      visit(CMPLDW_MANIFEST, systems.cmpldw...);
      visit(CMPLDWNF_MANIFEST, systems.cmpldwnf...);
      visit(DLIGHT_MANIFEST, systems.dlight...);
      visit(EXTL_MANIFEST, systems.extl...);
      visit(IEEL_MANIFEST, systems.ieel...);
      visit(INDMOT1P_MANIFEST, systems.indmot1p...);
      visit(INDMOT1PPTR_MANIFEST, systems.indmot1pptr...);
      visit(INDMOT3PA_MANIFEST, systems.indmot3pa...);
      visit(LD1PAC_MANIFEST, systems.ld1pac...);
      visit(LDELEC_MANIFEST, systems.ldelec...);
      visit(LDEV1_MANIFEST, systems.ldev1...);
      visit(LDFR_MANIFEST, systems.ldfr...);
      visit(LDVFDA_MANIFEST, systems.ldvfda...);
      visit(MOTOR1_MANIFEST, systems.motor1...);
      visit(MOTORC_MANIFEST, systems.motorc...);
      visit(MOTORCMP_MANIFEST, systems.motorcmp...);
      visit(MOTORW_MANIFEST, systems.motorw...);
      visit(MOTORX_MANIFEST, systems.motorx...);
      visit(PERC1_MANIFEST, systems.perc1...);
      visit(PERC2_MANIFEST, systems.perc2...);
      visit(WSCC_MANIFEST, systems.wscc...);
      visit(CONSTANT_SIGNAL_SOURCE_MANIFEST, systems.constant_source...);
      visit(FUNCTION_SIGNAL_SOURCE_MANIFEST, systems.function_source...);
    }

    /**
     * @brief Generate system model data from a JSON input file
     */
    SystemModelData<double, size_t> parseSystemModelData(std::istream& stream);
    SystemModelData<double, size_t> parseSystemModelData(std::istream&& stream);
    SystemModelData<double, size_t> parseSystemModelData(const std::filesystem::path& filePath);

    /**
     * @brief Apply a JSON state file to system model data
     */
    void applyState(const std::filesystem::path& filePath, SystemModelData<double, size_t>& data);
  } // namespace PhasorDynamics
} // namespace GridKit
