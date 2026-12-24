#pragma once

#include <filesystem>
#include <istream>
#include <optional>
#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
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
#include <GridKit/Model/PhasorDynamics/Controller/REECB/ReecbData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECC/ReeccData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECD/ReecdData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/ReeceData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>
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
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/RegcaData.hpp>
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
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1aData.hpp>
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
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1Data.hpp>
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
#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/ScrxData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPtiData.hpp>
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
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiData.hpp>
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
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovData.hpp>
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
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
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
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTOR1/Motor1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORC/MotorcData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORCMP/MotorcmpData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORW/MotorwData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORX/MotorxData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC2/Perc2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/WSCC/WsccData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/BPASF/BpasfData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEE2ST/Iee2stData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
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
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAE/GensaeData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/GensalData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPF/GentpfData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPJ/GentpjData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTRA/GentraData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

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
      using RealT                   = real_type;
      using IdxT                    = index_type;
      using BranchDataT             = BranchData<RealT, IdxT>;
      using BusDataT                = BusData<RealT, IdxT>;
      using RegcaDataT              = Converter::RegcaData<RealT, IdxT>;
      using CbestDataT              = Converter::CbestData<RealT, IdxT>;
      using ChsvctDataT             = Converter::ChsvctData<RealT, IdxT>;
      using Cimtr1DataT             = Converter::Cimtr1Data<RealT, IdxT>;
      using Cimtr3DataT             = Converter::Cimtr3Data<RealT, IdxT>;
      using CstattDataT             = Converter::CstattData<RealT, IdxT>;
      using Csvgn1DataT             = Converter::Csvgn1Data<RealT, IdxT>;
      using Csvgn3DataT             = Converter::Csvgn3Data<RealT, IdxT>;
      using Csvgn5DataT             = Converter::Csvgn5Data<RealT, IdxT>;
      using Csvgn6DataT             = Converter::Csvgn6Data<RealT, IdxT>;
      using DeraDataT               = Converter::DeraData<RealT, IdxT>;
      using DgpvDataT               = Converter::DgpvData<RealT, IdxT>;
      using GenindDataT             = Converter::GenindData<RealT, IdxT>;
      using GenwriDataT             = Converter::GenwriData<RealT, IdxT>;
      using GewtgDataT              = Converter::GewtgData<RealT, IdxT>;
      using Pv1gDataT               = Converter::Pv1gData<RealT, IdxT>;
      using Pvd1DataT               = Converter::Pvd1Data<RealT, IdxT>;
      using RegcbDataT              = Converter::RegcbData<RealT, IdxT>;
      using RegccDataT              = Converter::RegccData<RealT, IdxT>;
      using Regfma1DataT            = Converter::Regfma1Data<RealT, IdxT>;
      using Regfmb1DataT            = Converter::Regfmb1Data<RealT, IdxT>;
      using Regfmc1DataT            = Converter::Regfmc1Data<RealT, IdxT>;
      using StconDataT              = Converter::StconData<RealT, IdxT>;
      using SvcwscDataT             = Converter::SvcwscData<RealT, IdxT>;
      using Svsmo1DataT             = Converter::Svsmo1Data<RealT, IdxT>;
      using Svsmo3DataT             = Converter::Svsmo3Data<RealT, IdxT>;
      using Vhvdc1DataT             = Converter::Vhvdc1Data<RealT, IdxT>;
      using Vhvdc2DataT             = Converter::Vhvdc2Data<RealT, IdxT>;
      using VscdctDataT             = Converter::VscdctData<RealT, IdxT>;
      using VwsccDataT              = Converter::VwsccData<RealT, IdxT>;
      using Wt1gDataT               = Converter::Wt1gData<RealT, IdxT>;
      using Wt1g1DataT              = Converter::Wt1g1Data<RealT, IdxT>;
      using Wt2gDataT               = Converter::Wt2gData<RealT, IdxT>;
      using Wt2g1DataT              = Converter::Wt2g1Data<RealT, IdxT>;
      using Wt3gDataT               = Converter::Wt3gData<RealT, IdxT>;
      using Wt3g1DataT              = Converter::Wt3g1Data<RealT, IdxT>;
      using Wt3g2DataT              = Converter::Wt3g2Data<RealT, IdxT>;
      using Wt4gDataT               = Converter::Wt4gData<RealT, IdxT>;
      using Wt4g1DataT              = Converter::Wt4g1Data<RealT, IdxT>;
      using ReecbDataT              = Controller::ReecbData<RealT, IdxT>;
      using Wtdta1DataT             = Governor::Wtdta1Data<RealT, IdxT>;
      using WtgtaDataT              = Governor::WtgtaData<RealT, IdxT>;
      using WtgtbDataT              = Governor::WtgtbData<RealT, IdxT>;
      using WtgaraDataT             = Controller::WtgaraData<RealT, IdxT>;
      using WtgtrqaDataT            = Controller::WtgtrqaData<RealT, IdxT>;
      using WtgptaDataT             = Controller::WtgptaData<RealT, IdxT>;
      using WtgptbDataT             = Controller::WtgptbData<RealT, IdxT>;
      using Wt2eDataT               = Controller::Wt2eData<RealT, IdxT>;
      using Wt2e1DataT              = Controller::Wt2e1Data<RealT, IdxT>;
      using Wt1tDataT               = Governor::Wt1tData<RealT, IdxT>;
      using Wt12t1DataT             = Governor::Wt12t1Data<RealT, IdxT>;
      using Wt2pDataT               = Controller::Wt2pData<RealT, IdxT>;
      using Wt12a1DataT             = Controller::Wt12a1Data<RealT, IdxT>;
      using Wt3e1DataT              = Controller::Wt3e1Data<RealT, IdxT>;
      using Wt4eDataT               = Controller::Wt4eData<RealT, IdxT>;
      using Wt4e1DataT              = Controller::Wt4e1Data<RealT, IdxT>;
      using Exwtg1DataT             = Controller::Exwtg1Data<RealT, IdxT>;
      using ExwtgeDataT             = Controller::ExwtgeData<RealT, IdxT>;
      using EwtgfcDataT             = Controller::EwtgfcData<RealT, IdxT>;
      using WndtgeDataT             = Governor::WndtgeData<RealT, IdxT>;
      using WndtrbDataT             = Governor::WndtrbData<RealT, IdxT>;
      using Wt3tDataT               = Governor::Wt3tData<RealT, IdxT>;
      using Wt3t1DataT              = Governor::Wt3t1Data<RealT, IdxT>;
      using Wt3p1DataT              = Controller::Wt3p1Data<RealT, IdxT>;
      using Wt4tDataT               = Governor::Wt4tData<RealT, IdxT>;
      using Pv1eDataT               = Controller::Pv1eData<RealT, IdxT>;
      using ReecaDataT              = Controller::ReecaData<RealT, IdxT>;
      using ReeccDataT              = Controller::ReeccData<RealT, IdxT>;
      using ReecdDataT              = Controller::ReecdData<RealT, IdxT>;
      using ReeceDataT              = Controller::ReeceData<RealT, IdxT>;
      using RepcaDataT              = Controller::RepcaData<RealT, IdxT>;
      using WtgwgoaDataT            = Controller::WtgwgoaData<RealT, IdxT>;
      using Lcfb1DataT              = Controller::Lcfb1Data<RealT, IdxT>;
      using Lcfb1ptiDataT           = Controller::Lcfb1ptiData<RealT, IdxT>;
      using Pauxss1aDataT           = Controller::Pauxss1aData<RealT, IdxT>;
      using Pf1DataT                = Controller::Pf1Data<RealT, IdxT>;
      using Pf2DataT                = Controller::Pf2Data<RealT, IdxT>;
      using RepcbDataT              = Controller::RepcbData<RealT, IdxT>;
      using RepccDataT              = Controller::RepccData<RealT, IdxT>;
      using RepcdDataT              = Controller::RepcdData<RealT, IdxT>;
      using Repcgfmc1DataT          = Controller::Repcgfmc1Data<RealT, IdxT>;
      using Var1DataT               = Controller::Var1Data<RealT, IdxT>;
      using Var2DataT               = Controller::Var2Data<RealT, IdxT>;
      using Tgov1DataT              = Governor::Tgov1Data<RealT, IdxT>;
      using Esdc1aDataT             = Exciter::Esdc1aData<RealT, IdxT>;
      using GastPtiDataT            = Governor::GastPtiData<RealT, IdxT>;
      using HygovDataT              = Governor::HygovData<RealT, IdxT>;
      using Bbgov1DataT             = Governor::Bbgov1Data<RealT, IdxT>;
      using BpaggDataT              = Governor::BpaggData<RealT, IdxT>;
      using BpaghDataT              = Governor::BpaghData<RealT, IdxT>;
      using BpagstaDataT            = Governor::BpagstaData<RealT, IdxT>;
      using BpagstbDataT            = Governor::BpagstbData<RealT, IdxT>;
      using BpagstcDataT            = Governor::BpagstcData<RealT, IdxT>;
      using BpagwtwDataT            = Governor::BpagwtwData<RealT, IdxT>;
      using Ccbt1DataT              = Governor::Ccbt1Data<RealT, IdxT>;
      using CrcmgvDataT             = Governor::CrcmgvData<RealT, IdxT>;
      using DegovDataT              = Governor::DegovData<RealT, IdxT>;
      using Degov1DataT             = Governor::Degov1Data<RealT, IdxT>;
      using G2wsccDataT             = Governor::G2wsccData<RealT, IdxT>;
      using Gast2aDataT             = Governor::Gast2aData<RealT, IdxT>;
      using Gast2aairDataT          = Governor::Gast2aairData<RealT, IdxT>;
      using GastdDataT              = Governor::GastdData<RealT, IdxT>;
      using GastgeDataT             = Governor::GastgeData<RealT, IdxT>;
      using GastwdDataT             = Governor::GastwdData<RealT, IdxT>;
      using GastwdairDataT          = Governor::GastwdairData<RealT, IdxT>;
      using Ggov1DataT              = Governor::Ggov1Data<RealT, IdxT>;
      using Ggov2DataT              = Governor::Ggov2Data<RealT, IdxT>;
      using Ggov3DataT              = Governor::Ggov3Data<RealT, IdxT>;
      using GpwsccDataT             = Governor::GpwsccData<RealT, IdxT>;
      using H6bDataT                = Governor::H6bData<RealT, IdxT>;
      using H6eDataT                = Governor::H6eData<RealT, IdxT>;
      using HrsgsimpleDataT         = Governor::HrsgsimpleData<RealT, IdxT>;
      using Hyg3DataT               = Governor::Hyg3Data<RealT, IdxT>;
      using Hygov2DataT             = Governor::Hygov2Data<RealT, IdxT>;
      using Hygov4DataT             = Governor::Hygov4Data<RealT, IdxT>;
      using HygovdDataT             = Governor::HygovdData<RealT, IdxT>;
      using HygovrDataT             = Governor::HygovrData<RealT, IdxT>;
      using Ieeeg1DataT             = Governor::Ieeeg1Data<RealT, IdxT>;
      using Ieeeg1pidDataT          = Governor::Ieeeg1pidData<RealT, IdxT>;
      using Ieeeg2DataT             = Governor::Ieeeg2Data<RealT, IdxT>;
      using Ieeeg3DataT             = Governor::Ieeeg3Data<RealT, IdxT>;
      using Ieeeg3geDataT           = Governor::Ieeeg3geData<RealT, IdxT>;
      using IeesgoDataT             = Governor::IeesgoData<RealT, IdxT>;
      using IeesgodDataT            = Governor::IeesgodData<RealT, IdxT>;
      using Isogov1DataT            = Governor::Isogov1Data<RealT, IdxT>;
      using PidgovDataT             = Governor::PidgovData<RealT, IdxT>;
      using Tgov1dDataT             = Governor::Tgov1dData<RealT, IdxT>;
      using Tgov2DataT              = Governor::Tgov2Data<RealT, IdxT>;
      using Tgov3DataT              = Governor::Tgov3Data<RealT, IdxT>;
      using Tgov5DataT              = Governor::Tgov5Data<RealT, IdxT>;
      using TurcztDataT             = Governor::TurcztData<RealT, IdxT>;
      using UcbgtDataT              = Governor::UcbgtData<RealT, IdxT>;
      using UccpssDataT             = Governor::UccpssData<RealT, IdxT>;
      using UhrsgDataT              = Governor::UhrsgData<RealT, IdxT>;
      using Urgs3tDataT             = Governor::Urgs3tData<RealT, IdxT>;
      using W2301DataT              = Governor::W2301Data<RealT, IdxT>;
      using WehgovDataT             = Governor::WehgovData<RealT, IdxT>;
      using WesgovDataT             = Governor::WesgovData<RealT, IdxT>;
      using WpidhyDataT             = Governor::WpidhyData<RealT, IdxT>;
      using WshyddDataT             = Governor::WshyddData<RealT, IdxT>;
      using WshygpDataT             = Governor::WshygpData<RealT, IdxT>;
      using Wsieg1DataT             = Governor::Wsieg1Data<RealT, IdxT>;
      using Ieeet1DataT             = Exciter::Ieeet1Data<RealT, IdxT>;
      using SexsPtiDataT            = Exciter::SexsPtiData<RealT, IdxT>;
      using Ac10cDataT              = Exciter::Ac10cData<RealT, IdxT>;
      using Ac11cDataT              = Exciter::Ac11cData<RealT, IdxT>;
      using Ac1cDataT               = Exciter::Ac1cData<RealT, IdxT>;
      using Ac2cDataT               = Exciter::Ac2cData<RealT, IdxT>;
      using Ac3cDataT               = Exciter::Ac3cData<RealT, IdxT>;
      using Ac4cDataT               = Exciter::Ac4cData<RealT, IdxT>;
      using Ac5cDataT               = Exciter::Ac5cData<RealT, IdxT>;
      using Ac6cDataT               = Exciter::Ac6cData<RealT, IdxT>;
      using Ac7cDataT               = Exciter::Ac7cData<RealT, IdxT>;
      using Ac8bDataT               = Exciter::Ac8bData<RealT, IdxT>;
      using Ac8cDataT               = Exciter::Ac8cData<RealT, IdxT>;
      using Ac9cDataT               = Exciter::Ac9cData<RealT, IdxT>;
      using Bbsex1DataT             = Exciter::Bbsex1Data<RealT, IdxT>;
      using BpaeaDataT              = Exciter::BpaeaData<RealT, IdxT>;
      using BpaebDataT              = Exciter::BpaebData<RealT, IdxT>;
      using BpaecDataT              = Exciter::BpaecData<RealT, IdxT>;
      using BpaedDataT              = Exciter::BpaedData<RealT, IdxT>;
      using BpaefDataT              = Exciter::BpaefData<RealT, IdxT>;
      using BpaegDataT              = Exciter::BpaegData<RealT, IdxT>;
      using BpaejDataT              = Exciter::BpaejData<RealT, IdxT>;
      using BpaekDataT              = Exciter::BpaekData<RealT, IdxT>;
      using BpafaDataT              = Exciter::BpafaData<RealT, IdxT>;
      using BpafbDataT              = Exciter::BpafbData<RealT, IdxT>;
      using BpafcDataT              = Exciter::BpafcData<RealT, IdxT>;
      using BpafdDataT              = Exciter::BpafdData<RealT, IdxT>;
      using BpafeDataT              = Exciter::BpafeData<RealT, IdxT>;
      using BpaffDataT              = Exciter::BpaffData<RealT, IdxT>;
      using BpafgDataT              = Exciter::BpafgData<RealT, IdxT>;
      using BpafhDataT              = Exciter::BpafhData<RealT, IdxT>;
      using BpafjDataT              = Exciter::BpafjData<RealT, IdxT>;
      using BpafkDataT              = Exciter::BpafkData<RealT, IdxT>;
      using BpaflDataT              = Exciter::BpaflData<RealT, IdxT>;
      using CelinDataT              = Exciter::CelinData<RealT, IdxT>;
      using Dc1cDataT               = Exciter::Dc1cData<RealT, IdxT>;
      using Dc2cDataT               = Exciter::Dc2cData<RealT, IdxT>;
      using Dc4cDataT               = Exciter::Dc4cData<RealT, IdxT>;
      using Emac1tDataT             = Exciter::Emac1tData<RealT, IdxT>;
      using Esac1aDataT             = Exciter::Esac1aData<RealT, IdxT>;
      using Esac2aDataT             = Exciter::Esac2aData<RealT, IdxT>;
      using Esac3aDataT             = Exciter::Esac3aData<RealT, IdxT>;
      using Esac4aDataT             = Exciter::Esac4aData<RealT, IdxT>;
      using Esac5aDataT             = Exciter::Esac5aData<RealT, IdxT>;
      using Esac6aDataT             = Exciter::Esac6aData<RealT, IdxT>;
      using Esac7bDataT             = Exciter::Esac7bData<RealT, IdxT>;
      using Esac8bDataT             = Exciter::Esac8bData<RealT, IdxT>;
      using Esac8bgeDataT           = Exciter::Esac8bgeData<RealT, IdxT>;
      using Esdc2aDataT             = Exciter::Esdc2aData<RealT, IdxT>;
      using Esdc3aDataT             = Exciter::Esdc3aData<RealT, IdxT>;
      using Esdc4bDataT             = Exciter::Esdc4bData<RealT, IdxT>;
      using Esst1aDataT             = Exciter::Esst1aData<RealT, IdxT>;
      using Esst2aDataT             = Exciter::Esst2aData<RealT, IdxT>;
      using Esst3aDataT             = Exciter::Esst3aData<RealT, IdxT>;
      using Esst4bDataT             = Exciter::Esst4bData<RealT, IdxT>;
      using Esst5bDataT             = Exciter::Esst5bData<RealT, IdxT>;
      using Esst6bDataT             = Exciter::Esst6bData<RealT, IdxT>;
      using Esst7bDataT             = Exciter::Esst7bData<RealT, IdxT>;
      using EsurryDataT             = Exciter::EsurryData<RealT, IdxT>;
      using Ex2000DataT             = Exciter::Ex2000Data<RealT, IdxT>;
      using Exac1DataT              = Exciter::Exac1Data<RealT, IdxT>;
      using Exac1aDataT             = Exciter::Exac1aData<RealT, IdxT>;
      using Exac1mDataT             = Exciter::Exac1mData<RealT, IdxT>;
      using Exac2DataT              = Exciter::Exac2Data<RealT, IdxT>;
      using Exac3DataT              = Exciter::Exac3Data<RealT, IdxT>;
      using Exac3aDataT             = Exciter::Exac3aData<RealT, IdxT>;
      using Exac4DataT              = Exciter::Exac4Data<RealT, IdxT>;
      using Exac6aDataT             = Exciter::Exac6aData<RealT, IdxT>;
      using Exac8bDataT             = Exciter::Exac8bData<RealT, IdxT>;
      using ExbasDataT              = Exciter::ExbasData<RealT, IdxT>;
      using ExbbcDataT              = Exciter::ExbbcData<RealT, IdxT>;
      using Exdc1DataT              = Exciter::Exdc1Data<RealT, IdxT>;
      using Exdc2aDataT             = Exciter::Exdc2aData<RealT, IdxT>;
      using Exdc2geDataT            = Exciter::Exdc2geData<RealT, IdxT>;
      using Exdc2ptiDataT           = Exciter::Exdc2ptiData<RealT, IdxT>;
      using Exdc4DataT              = Exciter::Exdc4Data<RealT, IdxT>;
      using ExeliDataT              = Exciter::ExeliData<RealT, IdxT>;
      using ExivoDataT              = Exciter::ExivoData<RealT, IdxT>;
      using Expic1DataT             = Exciter::Expic1Data<RealT, IdxT>;
      using Exst1geDataT            = Exciter::Exst1geData<RealT, IdxT>;
      using Exst1ptiDataT           = Exciter::Exst1ptiData<RealT, IdxT>;
      using Exst2DataT              = Exciter::Exst2Data<RealT, IdxT>;
      using Exst2aDataT             = Exciter::Exst2aData<RealT, IdxT>;
      using Exst3DataT              = Exciter::Exst3Data<RealT, IdxT>;
      using Exst3aDataT             = Exciter::Exst3aData<RealT, IdxT>;
      using Exst4bDataT             = Exciter::Exst4bData<RealT, IdxT>;
      using Ieeet2DataT             = Exciter::Ieeet2Data<RealT, IdxT>;
      using Ieeet3DataT             = Exciter::Ieeet3Data<RealT, IdxT>;
      using Ieeet4DataT             = Exciter::Ieeet4Data<RealT, IdxT>;
      using Ieeet5DataT             = Exciter::Ieeet5Data<RealT, IdxT>;
      using Ieeex1DataT             = Exciter::Ieeex1Data<RealT, IdxT>;
      using Ieeex2DataT             = Exciter::Ieeex2Data<RealT, IdxT>;
      using Ieeex3DataT             = Exciter::Ieeex3Data<RealT, IdxT>;
      using Ieeex4DataT             = Exciter::Ieeex4Data<RealT, IdxT>;
      using Ieet1aDataT             = Exciter::Ieet1aData<RealT, IdxT>;
      using Ieet1bDataT             = Exciter::Ieet1bData<RealT, IdxT>;
      using Ieet5aDataT             = Exciter::Ieet5aData<RealT, IdxT>;
      using Ieex2aDataT             = Exciter::Ieex2aData<RealT, IdxT>;
      using IvoexDataT              = Exciter::IvoexData<RealT, IdxT>;
      using MexsDataT               = Exciter::MexsData<RealT, IdxT>;
      using RexsDataT               = Exciter::RexsData<RealT, IdxT>;
      using Rexsy1DataT             = Exciter::Rexsy1Data<RealT, IdxT>;
      using RexsysDataT             = Exciter::RexsysData<RealT, IdxT>;
      using ScrxDataT               = Exciter::ScrxData<RealT, IdxT>;
      using SexsgeDataT             = Exciter::SexsgeData<RealT, IdxT>;
      using St10cDataT              = Exciter::St10cData<RealT, IdxT>;
      using St1cDataT               = Exciter::St1cData<RealT, IdxT>;
      using St2cDataT               = Exciter::St2cData<RealT, IdxT>;
      using St3cDataT               = Exciter::St3cData<RealT, IdxT>;
      using St4cDataT               = Exciter::St4cData<RealT, IdxT>;
      using St5cDataT               = Exciter::St5cData<RealT, IdxT>;
      using St6cDataT               = Exciter::St6cData<RealT, IdxT>;
      using St6cptiDataT            = Exciter::St6cptiData<RealT, IdxT>;
      using St7cDataT               = Exciter::St7cData<RealT, IdxT>;
      using St8cDataT               = Exciter::St8cData<RealT, IdxT>;
      using St9cDataT               = Exciter::St9cData<RealT, IdxT>;
      using TexsDataT               = Exciter::TexsData<RealT, IdxT>;
      using Urst5tDataT             = Exciter::Urst5tData<RealT, IdxT>;
      using IeeestDataT             = Stabilizer::IeeestData<RealT, IdxT>;
      using Basoel2DataT            = Controller::Basoel2Data<RealT, IdxT>;
      using BpasfDataT              = Stabilizer::BpasfData<RealT, IdxT>;
      using Iee2stDataT             = Stabilizer::Iee2stData<RealT, IdxT>;
      using IvostDataT              = Stabilizer::IvostData<RealT, IdxT>;
      using Maxex1DataT             = Controller::Maxex1Data<RealT, IdxT>;
      using Maxex2DataT             = Controller::Maxex2Data<RealT, IdxT>;
      using Mnlex1DataT             = Controller::Mnlex1Data<RealT, IdxT>;
      using Mnlex2DataT             = Controller::Mnlex2Data<RealT, IdxT>;
      using Mnlex3DataT             = Controller::Mnlex3Data<RealT, IdxT>;
      using Oel1DataT               = Controller::Oel1Data<RealT, IdxT>;
      using Oel1bDataT              = Controller::Oel1bData<RealT, IdxT>;
      using Oel2cDataT              = Controller::Oel2cData<RealT, IdxT>;
      using Oel3cDataT              = Controller::Oel3cData<RealT, IdxT>;
      using Oel4cDataT              = Controller::Oel4cData<RealT, IdxT>;
      using Oel5cDataT              = Controller::Oel5cData<RealT, IdxT>;
      using PfqrgDataT              = Stabilizer::PfqrgData<RealT, IdxT>;
      using Pss1aDataT              = Stabilizer::Pss1aData<RealT, IdxT>;
      using Pss2aDataT              = Stabilizer::Pss2aData<RealT, IdxT>;
      using Pss2bDataT              = Stabilizer::Pss2bData<RealT, IdxT>;
      using Pss2cDataT              = Stabilizer::Pss2cData<RealT, IdxT>;
      using Pss3bDataT              = Stabilizer::Pss3bData<RealT, IdxT>;
      using Pss3cDataT              = Stabilizer::Pss3cData<RealT, IdxT>;
      using Pss4bDataT              = Stabilizer::Pss4bData<RealT, IdxT>;
      using Pss4cDataT              = Stabilizer::Pss4cData<RealT, IdxT>;
      using Pss5cDataT              = Stabilizer::Pss5cData<RealT, IdxT>;
      using Pss6cDataT              = Stabilizer::Pss6cData<RealT, IdxT>;
      using Pss7cDataT              = Stabilizer::Pss7cData<RealT, IdxT>;
      using PsssbDataT              = Stabilizer::PsssbData<RealT, IdxT>;
      using PssshDataT              = Stabilizer::PssshData<RealT, IdxT>;
      using Ptist1DataT             = Stabilizer::Ptist1Data<RealT, IdxT>;
      using Ptist3DataT             = Stabilizer::Ptist3Data<RealT, IdxT>;
      using Scl1cDataT              = Controller::Scl1cData<RealT, IdxT>;
      using Scl2cDataT              = Controller::Scl2cData<RealT, IdxT>;
      using St2cutDataT             = Stabilizer::St2cutData<RealT, IdxT>;
      using Stab1DataT              = Stabilizer::Stab1Data<RealT, IdxT>;
      using Stab2aDataT             = Stabilizer::Stab2aData<RealT, IdxT>;
      using Stab3DataT              = Stabilizer::Stab3Data<RealT, IdxT>;
      using Stab4DataT              = Stabilizer::Stab4Data<RealT, IdxT>;
      using StbsvcDataT             = Stabilizer::StbsvcData<RealT, IdxT>;
      using Uel1DataT               = Controller::Uel1Data<RealT, IdxT>;
      using Uel2DataT               = Controller::Uel2Data<RealT, IdxT>;
      using Uel2cDataT              = Controller::Uel2cData<RealT, IdxT>;
      using WsccstDataT             = Stabilizer::WsccstData<RealT, IdxT>;
      using GenrouDataT             = GenrouData<RealT, IdxT>;
      using GensalDataT             = GensalData<RealT, IdxT>;
      using GenClassicalDataT       = GenClassicalData<RealT, IdxT>;
      using GenPwFluxDecayDataT     = GenPwFluxDecayData<RealT, IdxT>;
      using GenPwTwoAxisDataT       = GenPwTwoAxisData<RealT, IdxT>;
      using GenqecDataT             = GenqecData<RealT, IdxT>;
      using GenqejDataT             = GenqejData<RealT, IdxT>;
      using GenroeDataT             = GenroeData<RealT, IdxT>;
      using GensaeDataT             = GensaeData<RealT, IdxT>;
      using GentpfDataT             = GentpfData<RealT, IdxT>;
      using GentpjDataT             = GentpjData<RealT, IdxT>;
      using GentraDataT             = GentraData<RealT, IdxT>;
      using LoadZDataT              = LoadZData<RealT, IdxT>;
      using LoadZIPDataT            = LoadZIPData<RealT, IdxT>;
      using BpainductionmotoriDataT = BpainductionmotoriData<RealT, IdxT>;
      using BpatypelaDataT          = BpatypelaData<RealT, IdxT>;
      using BpatypelbDataT          = BpatypelbData<RealT, IdxT>;
      using Cim5DataT               = Cim5Data<RealT, IdxT>;
      using Cim5ptrDataT            = Cim5ptrData<RealT, IdxT>;
      using Cim6DataT               = Cim6Data<RealT, IdxT>;
      using Cimtr2DataT             = Cimtr2Data<RealT, IdxT>;
      using CimwDataT               = CimwData<RealT, IdxT>;
      using CmldDataT               = CmldData<RealT, IdxT>;
      using CmpldwDataT             = CmpldwData<RealT, IdxT>;
      using CmpldwnfDataT           = CmpldwnfData<RealT, IdxT>;
      using DlightDataT             = DlightData<RealT, IdxT>;
      using ExtlDataT               = ExtlData<RealT, IdxT>;
      using IeelDataT               = IeelData<RealT, IdxT>;
      using Indmot1pDataT           = Indmot1pData<RealT, IdxT>;
      using Indmot1pptrDataT        = Indmot1pptrData<RealT, IdxT>;
      using Indmot3paDataT          = Indmot3paData<RealT, IdxT>;
      using Ld1pacDataT             = Ld1pacData<RealT, IdxT>;
      using LdelecDataT             = LdelecData<RealT, IdxT>;
      using Ldev1DataT              = Ldev1Data<RealT, IdxT>;
      using LdfrDataT               = LdfrData<RealT, IdxT>;
      using LdvfdaDataT             = LdvfdaData<RealT, IdxT>;
      using Motor1DataT             = Motor1Data<RealT, IdxT>;
      using MotorcDataT             = MotorcData<RealT, IdxT>;
      using MotorcmpDataT           = MotorcmpData<RealT, IdxT>;
      using MotorwDataT             = MotorwData<RealT, IdxT>;
      using MotorxDataT             = MotorxData<RealT, IdxT>;
      using Perc1DataT              = Perc1Data<RealT, IdxT>;
      using Perc2DataT              = Perc2Data<RealT, IdxT>;
      using WsccDataT               = WsccData<RealT, IdxT>;
      using ConstantSourceT         = ConstantSignalSourceData<RealT, IdxT>;
      using FunctionSourceT         = FunctionSignalSourceData<RealT, IdxT>;
      using SignalDataT             = SignalNodeData<RealT, IdxT>;
      using MonitorSinkSpec         = Model::VariableMonitorBase::SinkSpec;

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
      std::vector<BusDataT>                bus;                ///< Buses within the model
      std::vector<BranchDataT>             branch;             ///< Branches within the model
      std::vector<RegcaDataT>              regca;              ///< REGCA converter instances within the model
      std::vector<CbestDataT>              cbest;              ///< CBEST converters within the model
      std::vector<ChsvctDataT>             chsvct;             ///< CHSVCT converters within the model
      std::vector<Cimtr1DataT>             cimtr1;             ///< CIMTR1 converters within the model
      std::vector<Cimtr3DataT>             cimtr3;             ///< CIMTR3 converters within the model
      std::vector<CstattDataT>             cstatt;             ///< CSTATT converters within the model
      std::vector<Csvgn1DataT>             csvgn1;             ///< CSVGN1 converters within the model
      std::vector<Csvgn3DataT>             csvgn3;             ///< CSVGN3 converters within the model
      std::vector<Csvgn5DataT>             csvgn5;             ///< CSVGN5 converters within the model
      std::vector<Csvgn6DataT>             csvgn6;             ///< CSVGN6 converters within the model
      std::vector<DeraDataT>               dera;               ///< DERA converters within the model
      std::vector<DgpvDataT>               dgpv;               ///< DGPV converters within the model
      std::vector<GenindDataT>             genind;             ///< GENIND converters within the model
      std::vector<GenwriDataT>             genwri;             ///< GENWRI converters within the model
      std::vector<GewtgDataT>              gewtg;              ///< GEWTG converters within the model
      std::vector<Pv1gDataT>               pv1g;               ///< PV1G converters within the model
      std::vector<Pvd1DataT>               pvd1;               ///< PVD1 converters within the model
      std::vector<RegcbDataT>              regcb;              ///< REGCB converters within the model
      std::vector<RegccDataT>              regcc;              ///< REGCC converters within the model
      std::vector<Regfma1DataT>            regfma1;            ///< REGFMA1 converters within the model
      std::vector<Regfmb1DataT>            regfmb1;            ///< REGFMB1 converters within the model
      std::vector<Regfmc1DataT>            regfmc1;            ///< REGFMC1 converters within the model
      std::vector<StconDataT>              stcon;              ///< STCON converters within the model
      std::vector<SvcwscDataT>             svcwsc;             ///< SVCWSC converters within the model
      std::vector<Svsmo1DataT>             svsmo1;             ///< SVSMO1 converters within the model
      std::vector<Svsmo3DataT>             svsmo3;             ///< SVSMO3 converters within the model
      std::vector<Vhvdc1DataT>             vhvdc1;             ///< VHVDC1 converters within the model
      std::vector<Vhvdc2DataT>             vhvdc2;             ///< VHVDC2 converters within the model
      std::vector<VscdctDataT>             vscdct;             ///< VSCDCT converters within the model
      std::vector<VwsccDataT>              vwscc;              ///< VWSCC converters within the model
      std::vector<Wt1gDataT>               wt1g;               ///< WT1G converters within the model
      std::vector<Wt1g1DataT>              wt1g1;              ///< WT1G1 converters within the model
      std::vector<Wt2gDataT>               wt2g;               ///< WT2G converters within the model
      std::vector<Wt2g1DataT>              wt2g1;              ///< WT2G1 converters within the model
      std::vector<Wt3gDataT>               wt3g;               ///< WT3G converters within the model
      std::vector<Wt3g1DataT>              wt3g1;              ///< WT3G1 converters within the model
      std::vector<Wt3g2DataT>              wt3g2;              ///< WT3G2 converters within the model
      std::vector<Wt4gDataT>               wt4g;               ///< WT4G converters within the model
      std::vector<Wt4g1DataT>              wt4g1;              ///< WT4G1 converters within the model
      std::vector<ReecbDataT>              reecb;              ///< REECB electrical controllers within the model
      std::vector<Wtdta1DataT>             wtdta1;             ///< WTDTA1 governors within the model
      std::vector<WtgtaDataT>              wtgta;              ///< WTGTA governors within the model
      std::vector<WtgtbDataT>              wtgtb;              ///< WTGTB governors within the model
      std::vector<WtgaraDataT>             wtgara;             ///< WTGARA controllers within the model
      std::vector<WtgtrqaDataT>            wtgtrqa;            ///< WTGTRQA controllers within the model
      std::vector<WtgptaDataT>             wtgpta;             ///< WTGPTA controllers within the model
      std::vector<WtgptbDataT>             wtgptb;             ///< WTGPTB controllers within the model
      std::vector<Wt2eDataT>               wt2e;               ///< WT2E controllers within the model
      std::vector<Wt2e1DataT>              wt2e1;              ///< WT2E1 controllers within the model
      std::vector<Wt1tDataT>               wt1t;               ///< WT1T governors within the model
      std::vector<Wt12t1DataT>             wt12t1;             ///< WT12T1 governors within the model
      std::vector<Wt2pDataT>               wt2p;               ///< WT2P controllers within the model
      std::vector<Wt12a1DataT>             wt12a1;             ///< WT12A1 controllers within the model
      std::vector<Wt3e1DataT>              wt3e1;              ///< WT3E1 controllers within the model
      std::vector<Wt4eDataT>               wt4e;               ///< WT4E controllers within the model
      std::vector<Wt4e1DataT>              wt4e1;              ///< WT4E1 controllers within the model
      std::vector<Exwtg1DataT>             exwtg1;             ///< EXWTG1 controllers within the model
      std::vector<ExwtgeDataT>             exwtge;             ///< EXWTGE controllers within the model
      std::vector<EwtgfcDataT>             ewtgfc;             ///< EWTGFC controllers within the model
      std::vector<WndtgeDataT>             wndtge;             ///< WNDTGE governors within the model
      std::vector<WndtrbDataT>             wndtrb;             ///< WNDTRB governors within the model
      std::vector<Wt3tDataT>               wt3t;               ///< WT3T governors within the model
      std::vector<Wt3t1DataT>              wt3t1;              ///< WT3T1 governors within the model
      std::vector<Wt3p1DataT>              wt3p1;              ///< WT3P1 controllers within the model
      std::vector<Wt4tDataT>               wt4t;               ///< WT4T governors within the model
      std::vector<Pv1eDataT>               pv1e;               ///< PV1E controllers within the model
      std::vector<ReecaDataT>              reeca;              ///< REECA controllers within the model
      std::vector<ReeccDataT>              reecc;              ///< REECC controllers within the model
      std::vector<ReecdDataT>              reecd;              ///< REECD controllers within the model
      std::vector<ReeceDataT>              reece;              ///< REECE controllers within the model
      std::vector<RepcaDataT>              repca;              ///< REPCA plant controllers within the model
      std::vector<WtgwgoaDataT>            wtgwgoa;            ///< WTGWGOA controllers within the model
      std::vector<Lcfb1DataT>              lcfb1;              ///< LCFB1 controllers within the model
      std::vector<Lcfb1ptiDataT>           lcfb1pti;           ///< LCFB1PTI controllers within the model
      std::vector<Pauxss1aDataT>           pauxss1a;           ///< PAUXSS1A controllers within the model
      std::vector<Pf1DataT>                pf1;                ///< PF1 controllers within the model
      std::vector<Pf2DataT>                pf2;                ///< PF2 controllers within the model
      std::vector<RepcbDataT>              repcb;              ///< REPCB controllers within the model
      std::vector<RepccDataT>              repcc;              ///< REPCC controllers within the model
      std::vector<RepcdDataT>              repcd;              ///< REPCD controllers within the model
      std::vector<Repcgfmc1DataT>          repcgfmc1;          ///< REPCGFMC1 controllers within the model
      std::vector<Var1DataT>               var1;               ///< VAR1 controllers within the model
      std::vector<Var2DataT>               var2;               ///< VAR2 controllers within the model
      std::vector<GenrouDataT>             genrou;             ///< GENROU instances within the model
      std::vector<GensalDataT>             gensal;             ///< GENSAL instances within the model
      std::vector<GenClassicalDataT>       genclassical;       ///< Classical generator instances within the model
      std::vector<GenPwFluxDecayDataT>     genpwfluxdecay;     ///< GENPWFluxDecay machines within the model
      std::vector<GenPwTwoAxisDataT>       genpwtwoaxis;       ///< GENPWTwoAxis machines within the model
      std::vector<GenqecDataT>             genqec;             ///< GENQEC machines within the model
      std::vector<GenqejDataT>             genqej;             ///< GENQEJ machines within the model
      std::vector<GenroeDataT>             genroe;             ///< GENROE machines within the model
      std::vector<GensaeDataT>             gensae;             ///< GENSAE machines within the model
      std::vector<GentpfDataT>             gentpf;             ///< GENTPF machines within the model
      std::vector<GentpjDataT>             gentpj;             ///< GENTPJ machines within the model
      std::vector<GentraDataT>             gentra;             ///< GENTRA machines within the model
      std::vector<LoadZDataT>              loadz;              ///< LoadZ instances within the model
      std::vector<LoadZIPDataT>            loadzip;            ///< LoadZIP instances within the model
      std::vector<BpainductionmotoriDataT> bpainductionmotori; ///< BPAINDUCTIONMOTORI loads within the model
      std::vector<BpatypelaDataT>          bpatypela;          ///< BPATYPELA loads within the model
      std::vector<BpatypelbDataT>          bpatypelb;          ///< BPATYPELB loads within the model
      std::vector<Cim5DataT>               cim5;               ///< CIM5 loads within the model
      std::vector<Cim5ptrDataT>            cim5ptr;            ///< CIM5PTR loads within the model
      std::vector<Cim6DataT>               cim6;               ///< CIM6 loads within the model
      std::vector<Cimtr2DataT>             cimtr2;             ///< CIMTR2 loads within the model
      std::vector<CimwDataT>               cimw;               ///< CIMW loads within the model
      std::vector<CmldDataT>               cmld;               ///< CMLD loads within the model
      std::vector<CmpldwDataT>             cmpldw;             ///< CMPLDW loads within the model
      std::vector<CmpldwnfDataT>           cmpldwnf;           ///< CMPLDWNF loads within the model
      std::vector<DlightDataT>             dlight;             ///< DLIGHT loads within the model
      std::vector<ExtlDataT>               extl;               ///< EXTL loads within the model
      std::vector<IeelDataT>               ieel;               ///< IEEL loads within the model
      std::vector<Indmot1pDataT>           indmot1p;           ///< INDMOT1P loads within the model
      std::vector<Indmot1pptrDataT>        indmot1pptr;        ///< INDMOT1PPTR loads within the model
      std::vector<Indmot3paDataT>          indmot3pa;          ///< INDMOT3PA loads within the model
      std::vector<Ld1pacDataT>             ld1pac;             ///< LD1PAC loads within the model
      std::vector<LdelecDataT>             ldelec;             ///< LDELEC loads within the model
      std::vector<Ldev1DataT>              ldev1;              ///< LDEV1 loads within the model
      std::vector<LdfrDataT>               ldfr;               ///< LDFR loads within the model
      std::vector<LdvfdaDataT>             ldvfda;             ///< LDVFDA loads within the model
      std::vector<Motor1DataT>             motor1;             ///< MOTOR1 loads within the model
      std::vector<MotorcDataT>             motorc;             ///< MOTORC loads within the model
      std::vector<MotorcmpDataT>           motorcmp;           ///< MOTORCMP loads within the model
      std::vector<MotorwDataT>             motorw;             ///< MOTORW loads within the model
      std::vector<MotorxDataT>             motorx;             ///< MOTORX loads within the model
      std::vector<Perc1DataT>              perc1;              ///< PERC1 loads within the model
      std::vector<Perc2DataT>              perc2;              ///< PERC2 loads within the model
      std::vector<WsccDataT>               wscc;               ///< WSCC loads within the model
      std::vector<Tgov1DataT>              gov;                ///< Governors within the model
      std::vector<Esdc1aDataT>             esdc1a;             ///< ESDC1A exciters within the model
      std::vector<GastPtiDataT>            gastpti;            ///< GASTPTI governors within the model
      std::vector<HygovDataT>              hygov;              ///< HYGOV governors within the model
      std::vector<Bbgov1DataT>             bbgov1;             ///< BBGOV1 governors within the model
      std::vector<BpaggDataT>              bpagg;              ///< BPAGG governors within the model
      std::vector<BpaghDataT>              bpagh;              ///< BPAGH governors within the model
      std::vector<BpagstaDataT>            bpagsta;            ///< BPAGSTA governors within the model
      std::vector<BpagstbDataT>            bpagstb;            ///< BPAGSTB governors within the model
      std::vector<BpagstcDataT>            bpagstc;            ///< BPAGSTC governors within the model
      std::vector<BpagwtwDataT>            bpagwtw;            ///< BPAGWTW governors within the model
      std::vector<Ccbt1DataT>              ccbt1;              ///< CCBT1 governors within the model
      std::vector<CrcmgvDataT>             crcmgv;             ///< CRCMGV governors within the model
      std::vector<DegovDataT>              degov;              ///< DEGOV governors within the model
      std::vector<Degov1DataT>             degov1;             ///< DEGOV1 governors within the model
      std::vector<G2wsccDataT>             g2wscc;             ///< G2WSCC governors within the model
      std::vector<Gast2aDataT>             gast2a;             ///< GAST2A governors within the model
      std::vector<Gast2aairDataT>          gast2aair;          ///< GAST2AAIR governors within the model
      std::vector<GastdDataT>              gastd;              ///< GASTD governors within the model
      std::vector<GastgeDataT>             gastge;             ///< GASTGE governors within the model
      std::vector<GastwdDataT>             gastwd;             ///< GASTWD governors within the model
      std::vector<GastwdairDataT>          gastwdair;          ///< GASTWDAIR governors within the model
      std::vector<Ggov1DataT>              ggov1;              ///< GGOV1 governors within the model
      std::vector<Ggov2DataT>              ggov2;              ///< GGOV2 governors within the model
      std::vector<Ggov3DataT>              ggov3;              ///< GGOV3 governors within the model
      std::vector<GpwsccDataT>             gpwscc;             ///< GPWSCC governors within the model
      std::vector<H6bDataT>                h6b;                ///< H6B governors within the model
      std::vector<H6eDataT>                h6e;                ///< H6E governors within the model
      std::vector<HrsgsimpleDataT>         hrsgsimple;         ///< HRSGSimple governors within the model
      std::vector<Hyg3DataT>               hyg3;               ///< HYG3 governors within the model
      std::vector<Hygov2DataT>             hygov2;             ///< HYGOV2 governors within the model
      std::vector<Hygov4DataT>             hygov4;             ///< HYGOV4 governors within the model
      std::vector<HygovdDataT>             hygovd;             ///< HYGOVD governors within the model
      std::vector<HygovrDataT>             hygovr;             ///< HYGOVR governors within the model
      std::vector<Ieeeg1DataT>             ieeeg1;             ///< IEEEG1 governors within the model
      std::vector<Ieeeg1pidDataT>          ieeeg1pid;          ///< IEEEG1PID governors within the model
      std::vector<Ieeeg2DataT>             ieeeg2;             ///< IEEEG2 governors within the model
      std::vector<Ieeeg3DataT>             ieeeg3;             ///< IEEEG3 governors within the model
      std::vector<Ieeeg3geDataT>           ieeeg3ge;           ///< IEEEG3GE governors within the model
      std::vector<IeesgoDataT>             ieesgo;             ///< IEESGO governors within the model
      std::vector<IeesgodDataT>            ieesgod;            ///< IEESGOD governors within the model
      std::vector<Isogov1DataT>            isogov1;            ///< ISOGOV1 governors within the model
      std::vector<PidgovDataT>             pidgov;             ///< PIDGOV governors within the model
      std::vector<Tgov1dDataT>             tgov1d;             ///< TGOV1D governors within the model
      std::vector<Tgov2DataT>              tgov2;              ///< TGOV2 governors within the model
      std::vector<Tgov3DataT>              tgov3;              ///< TGOV3 governors within the model
      std::vector<Tgov5DataT>              tgov5;              ///< TGOV5 governors within the model
      std::vector<TurcztDataT>             turczt;             ///< TURCZT governors within the model
      std::vector<UcbgtDataT>              ucbgt;              ///< UCBGT governors within the model
      std::vector<UccpssDataT>             uccpss;             ///< UCCPSS governors within the model
      std::vector<UhrsgDataT>              uhrsg;              ///< UHRSG governors within the model
      std::vector<Urgs3tDataT>             urgs3t;             ///< URGS3T governors within the model
      std::vector<W2301DataT>              w2301;              ///< W2301 governors within the model
      std::vector<WehgovDataT>             wehgov;             ///< WEHGOV governors within the model
      std::vector<WesgovDataT>             wesgov;             ///< WESGOV governors within the model
      std::vector<WpidhyDataT>             wpidhy;             ///< WPIDHY governors within the model
      std::vector<WshyddDataT>             wshydd;             ///< WSHYDD governors within the model
      std::vector<WshygpDataT>             wshygp;             ///< WSHYGP governors within the model
      std::vector<Wsieg1DataT>             wsieg1;             ///< WSIEG1 governors within the model
      std::vector<Ieeet1DataT>             exciter;            ///< Exciters within the model
      std::vector<SexsPtiDataT>            sexspti;            ///< SEXS-PTI exciters within the model
      std::vector<Ac10cDataT>              ac10c;              ///< AC10C exciters within the model
      std::vector<Ac11cDataT>              ac11c;              ///< AC11C exciters within the model
      std::vector<Ac1cDataT>               ac1c;               ///< AC1C exciters within the model
      std::vector<Ac2cDataT>               ac2c;               ///< AC2C exciters within the model
      std::vector<Ac3cDataT>               ac3c;               ///< AC3C exciters within the model
      std::vector<Ac4cDataT>               ac4c;               ///< AC4C exciters within the model
      std::vector<Ac5cDataT>               ac5c;               ///< AC5C exciters within the model
      std::vector<Ac6cDataT>               ac6c;               ///< AC6C exciters within the model
      std::vector<Ac7cDataT>               ac7c;               ///< AC7C exciters within the model
      std::vector<Ac8bDataT>               ac8b;               ///< AC8B exciters within the model
      std::vector<Ac8cDataT>               ac8c;               ///< AC8C exciters within the model
      std::vector<Ac9cDataT>               ac9c;               ///< AC9C exciters within the model
      std::vector<Bbsex1DataT>             bbsex1;             ///< BBSEX1 exciters within the model
      std::vector<BpaeaDataT>              bpaea;              ///< BPAEA exciters within the model
      std::vector<BpaebDataT>              bpaeb;              ///< BPAEB exciters within the model
      std::vector<BpaecDataT>              bpaec;              ///< BPAEC exciters within the model
      std::vector<BpaedDataT>              bpaed;              ///< BPAED exciters within the model
      std::vector<BpaefDataT>              bpaef;              ///< BPAEF exciters within the model
      std::vector<BpaegDataT>              bpaeg;              ///< BPAEG exciters within the model
      std::vector<BpaejDataT>              bpaej;              ///< BPAEJ exciters within the model
      std::vector<BpaekDataT>              bpaek;              ///< BPAEK exciters within the model
      std::vector<BpafaDataT>              bpafa;              ///< BPAFA exciters within the model
      std::vector<BpafbDataT>              bpafb;              ///< BPAFB exciters within the model
      std::vector<BpafcDataT>              bpafc;              ///< BPAFC exciters within the model
      std::vector<BpafdDataT>              bpafd;              ///< BPAFD exciters within the model
      std::vector<BpafeDataT>              bpafe;              ///< BPAFE exciters within the model
      std::vector<BpaffDataT>              bpaff;              ///< BPAFF exciters within the model
      std::vector<BpafgDataT>              bpafg;              ///< BPAFG exciters within the model
      std::vector<BpafhDataT>              bpafh;              ///< BPAFH exciters within the model
      std::vector<BpafjDataT>              bpafj;              ///< BPAFJ exciters within the model
      std::vector<BpafkDataT>              bpafk;              ///< BPAFK exciters within the model
      std::vector<BpaflDataT>              bpafl;              ///< BPAFL exciters within the model
      std::vector<CelinDataT>              celin;              ///< CELIN exciters within the model
      std::vector<Dc1cDataT>               dc1c;               ///< DC1C exciters within the model
      std::vector<Dc2cDataT>               dc2c;               ///< DC2C exciters within the model
      std::vector<Dc4cDataT>               dc4c;               ///< DC4C exciters within the model
      std::vector<Emac1tDataT>             emac1t;             ///< EMAC1T exciters within the model
      std::vector<Esac1aDataT>             esac1a;             ///< ESAC1A exciters within the model
      std::vector<Esac2aDataT>             esac2a;             ///< ESAC2A exciters within the model
      std::vector<Esac3aDataT>             esac3a;             ///< ESAC3A exciters within the model
      std::vector<Esac4aDataT>             esac4a;             ///< ESAC4A exciters within the model
      std::vector<Esac5aDataT>             esac5a;             ///< ESAC5A exciters within the model
      std::vector<Esac6aDataT>             esac6a;             ///< ESAC6A exciters within the model
      std::vector<Esac7bDataT>             esac7b;             ///< ESAC7B exciters within the model
      std::vector<Esac8bDataT>             esac8b;             ///< ESAC8B exciters within the model
      std::vector<Esac8bgeDataT>           esac8bge;           ///< ESAC8BGE exciters within the model
      std::vector<Esdc2aDataT>             esdc2a;             ///< ESDC2A exciters within the model
      std::vector<Esdc3aDataT>             esdc3a;             ///< ESDC3A exciters within the model
      std::vector<Esdc4bDataT>             esdc4b;             ///< ESDC4B exciters within the model
      std::vector<Esst1aDataT>             esst1a;             ///< ESST1A exciters within the model
      std::vector<Esst2aDataT>             esst2a;             ///< ESST2A exciters within the model
      std::vector<Esst3aDataT>             esst3a;             ///< ESST3A exciters within the model
      std::vector<Esst4bDataT>             esst4b;             ///< ESST4B exciters within the model
      std::vector<Esst5bDataT>             esst5b;             ///< ESST5B exciters within the model
      std::vector<Esst6bDataT>             esst6b;             ///< ESST6B exciters within the model
      std::vector<Esst7bDataT>             esst7b;             ///< ESST7B exciters within the model
      std::vector<EsurryDataT>             esurry;             ///< ESURRY exciters within the model
      std::vector<Ex2000DataT>             ex2000;             ///< EX2000 exciters within the model
      std::vector<Exac1DataT>              exac1;              ///< EXAC1 exciters within the model
      std::vector<Exac1aDataT>             exac1a;             ///< EXAC1A exciters within the model
      std::vector<Exac1mDataT>             exac1m;             ///< EXAC1M exciters within the model
      std::vector<Exac2DataT>              exac2;              ///< EXAC2 exciters within the model
      std::vector<Exac3DataT>              exac3;              ///< EXAC3 exciters within the model
      std::vector<Exac3aDataT>             exac3a;             ///< EXAC3A exciters within the model
      std::vector<Exac4DataT>              exac4;              ///< EXAC4 exciters within the model
      std::vector<Exac6aDataT>             exac6a;             ///< EXAC6A exciters within the model
      std::vector<Exac8bDataT>             exac8b;             ///< EXAC8B exciters within the model
      std::vector<ExbasDataT>              exbas;              ///< EXBAS exciters within the model
      std::vector<ExbbcDataT>              exbbc;              ///< EXBBC exciters within the model
      std::vector<Exdc1DataT>              exdc1;              ///< EXDC1 exciters within the model
      std::vector<Exdc2aDataT>             exdc2a;             ///< EXDC2A exciters within the model
      std::vector<Exdc2geDataT>            exdc2ge;            ///< EXDC2GE exciters within the model
      std::vector<Exdc2ptiDataT>           exdc2pti;           ///< EXDC2PTI exciters within the model
      std::vector<Exdc4DataT>              exdc4;              ///< EXDC4 exciters within the model
      std::vector<ExeliDataT>              exeli;              ///< EXELI exciters within the model
      std::vector<ExivoDataT>              exivo;              ///< EXIVO exciters within the model
      std::vector<Expic1DataT>             expic1;             ///< EXPIC1 exciters within the model
      std::vector<Exst1geDataT>            exst1ge;            ///< EXST1GE exciters within the model
      std::vector<Exst1ptiDataT>           exst1pti;           ///< EXST1PTI exciters within the model
      std::vector<Exst2DataT>              exst2;              ///< EXST2 exciters within the model
      std::vector<Exst2aDataT>             exst2a;             ///< EXST2A exciters within the model
      std::vector<Exst3DataT>              exst3;              ///< EXST3 exciters within the model
      std::vector<Exst3aDataT>             exst3a;             ///< EXST3A exciters within the model
      std::vector<Exst4bDataT>             exst4b;             ///< EXST4B exciters within the model
      std::vector<Ieeet2DataT>             ieeet2;             ///< IEEET2 exciters within the model
      std::vector<Ieeet3DataT>             ieeet3;             ///< IEEET3 exciters within the model
      std::vector<Ieeet4DataT>             ieeet4;             ///< IEEET4 exciters within the model
      std::vector<Ieeet5DataT>             ieeet5;             ///< IEEET5 exciters within the model
      std::vector<Ieeex1DataT>             ieeex1;             ///< IEEEX1 exciters within the model
      std::vector<Ieeex2DataT>             ieeex2;             ///< IEEEX2 exciters within the model
      std::vector<Ieeex3DataT>             ieeex3;             ///< IEEEX3 exciters within the model
      std::vector<Ieeex4DataT>             ieeex4;             ///< IEEEX4 exciters within the model
      std::vector<Ieet1aDataT>             ieet1a;             ///< IEET1A exciters within the model
      std::vector<Ieet1bDataT>             ieet1b;             ///< IEET1B exciters within the model
      std::vector<Ieet5aDataT>             ieet5a;             ///< IEET5A exciters within the model
      std::vector<Ieex2aDataT>             ieex2a;             ///< IEEX2A exciters within the model
      std::vector<IvoexDataT>              ivoex;              ///< IVOEX exciters within the model
      std::vector<MexsDataT>               mexs;               ///< MEXS exciters within the model
      std::vector<RexsDataT>               rexs;               ///< REXS exciters within the model
      std::vector<Rexsy1DataT>             rexsy1;             ///< REXSY1 exciters within the model
      std::vector<RexsysDataT>             rexsys;             ///< REXSYS exciters within the model
      std::vector<ScrxDataT>               scrx;               ///< SCRX exciters within the model
      std::vector<SexsgeDataT>             sexsge;             ///< SEXSGE exciters within the model
      std::vector<St10cDataT>              st10c;              ///< ST10C exciters within the model
      std::vector<St1cDataT>               st1c;               ///< ST1C exciters within the model
      std::vector<St2cDataT>               st2c;               ///< ST2C exciters within the model
      std::vector<St3cDataT>               st3c;               ///< ST3C exciters within the model
      std::vector<St4cDataT>               st4c;               ///< ST4C exciters within the model
      std::vector<St5cDataT>               st5c;               ///< ST5C exciters within the model
      std::vector<St6cDataT>               st6c;               ///< ST6C exciters within the model
      std::vector<St6cptiDataT>            st6cpti;            ///< ST6CPTI exciters within the model
      std::vector<St7cDataT>               st7c;               ///< ST7C exciters within the model
      std::vector<St8cDataT>               st8c;               ///< ST8C exciters within the model
      std::vector<St9cDataT>               st9c;               ///< ST9C exciters within the model
      std::vector<TexsDataT>               texs;               ///< TEXS exciters within the model
      std::vector<Urst5tDataT>             urst5t;             ///< URST5T exciters within the model
      std::vector<IeeestDataT>             stabilizer;         ///< Stabilizers within the model
      std::vector<Basoel2DataT>            basoel2;            ///< BASOEL2 limiters within the model
      std::vector<BpasfDataT>              bpasf;              ///< BPASF stabilizers within the model
      std::vector<Iee2stDataT>             iee2st;             ///< IEE2ST stabilizers within the model
      std::vector<IvostDataT>              ivost;              ///< IVOST stabilizers within the model
      std::vector<Maxex1DataT>             maxex1;             ///< MAXEX1 limiters within the model
      std::vector<Maxex2DataT>             maxex2;             ///< MAXEX2 limiters within the model
      std::vector<Mnlex1DataT>             mnlex1;             ///< MNLEX1 limiters within the model
      std::vector<Mnlex2DataT>             mnlex2;             ///< MNLEX2 limiters within the model
      std::vector<Mnlex3DataT>             mnlex3;             ///< MNLEX3 limiters within the model
      std::vector<Oel1DataT>               oel1;               ///< OEL1 limiters within the model
      std::vector<Oel1bDataT>              oel1b;              ///< OEL1B limiters within the model
      std::vector<Oel2cDataT>              oel2c;              ///< OEL2C limiters within the model
      std::vector<Oel3cDataT>              oel3c;              ///< OEL3C limiters within the model
      std::vector<Oel4cDataT>              oel4c;              ///< OEL4C limiters within the model
      std::vector<Oel5cDataT>              oel5c;              ///< OEL5C limiters within the model
      std::vector<PfqrgDataT>              pfqrg;              ///< PFQRG stabilizers within the model
      std::vector<Pss1aDataT>              pss1a;              ///< PSS1A stabilizers within the model
      std::vector<Pss2aDataT>              pss2a;              ///< PSS2A stabilizers within the model
      std::vector<Pss2bDataT>              pss2b;              ///< PSS2B stabilizers within the model
      std::vector<Pss2cDataT>              pss2c;              ///< PSS2C stabilizers within the model
      std::vector<Pss3bDataT>              pss3b;              ///< PSS3B stabilizers within the model
      std::vector<Pss3cDataT>              pss3c;              ///< PSS3C stabilizers within the model
      std::vector<Pss4bDataT>              pss4b;              ///< PSS4B stabilizers within the model
      std::vector<Pss4cDataT>              pss4c;              ///< PSS4C stabilizers within the model
      std::vector<Pss5cDataT>              pss5c;              ///< PSS5C stabilizers within the model
      std::vector<Pss6cDataT>              pss6c;              ///< PSS6C stabilizers within the model
      std::vector<Pss7cDataT>              pss7c;              ///< PSS7C stabilizers within the model
      std::vector<PsssbDataT>              psssb;              ///< PSSSB stabilizers within the model
      std::vector<PssshDataT>              psssh;              ///< PSSSH stabilizers within the model
      std::vector<Ptist1DataT>             ptist1;             ///< PTIST1 stabilizers within the model
      std::vector<Ptist3DataT>             ptist3;             ///< PTIST3 stabilizers within the model
      std::vector<Scl1cDataT>              scl1c;              ///< SCL1C limiters within the model
      std::vector<Scl2cDataT>              scl2c;              ///< SCL2C limiters within the model
      std::vector<St2cutDataT>             st2cut;             ///< ST2CUT stabilizers within the model
      std::vector<Stab1DataT>              stab1;              ///< STAB1 stabilizers within the model
      std::vector<Stab2aDataT>             stab2a;             ///< STAB2A stabilizers within the model
      std::vector<Stab3DataT>              stab3;              ///< STAB3 stabilizers within the model
      std::vector<Stab4DataT>              stab4;              ///< STAB4 stabilizers within the model
      std::vector<StbsvcDataT>             stbsvc;             ///< STBSVC stabilizers within the model
      std::vector<Uel1DataT>               uel1;               ///< UEL1 limiters within the model
      std::vector<Uel2DataT>               uel2;               ///< UEL2 limiters within the model
      std::vector<Uel2cDataT>              uel2c;              ///< UEL2C limiters within the model
      std::vector<WsccstDataT>             wsccst;             ///< WSCCST stabilizers within the model
      std::vector<ConstantSourceT>         constant_source;    ///< Constant signal sources within the model
      std::vector<FunctionSourceT>         function_source;    ///< Function signal sources within the model
      std::vector<SignalDataT>             signal;             ///< Signal nodes

      /// Monitor sink specs
      std::vector<MonitorSinkSpec> monitor_sink;

      /// Subsystem ID, unique in the hierarchy; empty for the top system
      std::string id;

      /// Hierarchy level: 0 for the top system, parent level + 1 for a subsystem
      IdxT level{0};

      /// Hierarchical subsystems; devices may use buses of this system and
      /// its ancestors. System bases must match this system's.
      std::vector<SystemModelData> subsystems;
    };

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
