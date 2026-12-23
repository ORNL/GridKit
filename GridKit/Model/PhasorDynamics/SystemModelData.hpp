#pragma once

#include <filesystem>
#include <istream>
#include <optional>
#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL1/Uel1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGARA/WtgaraData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTA/WtgptaData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/WtgtrqaData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSTATT/CstattData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCC/RegccData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/SvcwscData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT4G1/Wt4g1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC1A/Esac1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC3A/Esac3aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC4A/Esac4aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC5A/Esac5aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC7B/Esac7bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC8B/Esac8bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC4B/Esdc4bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST1A/Esst1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST2A/Esst2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST3A/Esst3aData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST5B/Esst5bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST6B/Esst6bData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXELI/ExeliData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/RexsData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/TEXS/TexsData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYG3/Hyg3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVR/HygovrData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3/Ieeeg3Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGO/IeesgoData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/ISOGOV1/Isogov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/PIDGOV/PidgovData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TURCZT/TurcztData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/URGS3T/Urgs3tData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/W2301/W2301Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WPIDHY/WpidhyData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSIEG1/Wsieg1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTGTA/WtgtaData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5/Cim5Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/EXTL/ExtlData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/IEEL/IeelData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS2A/Pss2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS4B/Pss4bData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/ST2CUT/St2cutData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB2A/Stab2aData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB4/Stab4Data.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENPWTwoAxis/GenPwTwoAxisData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROE/GenroeData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAE/GensaeData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPF/GentpfData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPJ/GentpjData.hpp>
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
      using CstattDataT = Converter::CstattData<RealT, IdxT>;
      using RegccDataT = Converter::RegccData<RealT, IdxT>;
      using Regfma1DataT = Converter::Regfma1Data<RealT, IdxT>;
      using SvcwscDataT = Converter::SvcwscData<RealT, IdxT>;
      using Wt4g1DataT = Converter::Wt4g1Data<RealT, IdxT>;
      using WtgtaDataT = Governor::WtgtaData<RealT, IdxT>;
      using WtgaraDataT = Controller::WtgaraData<RealT, IdxT>;
      using WtgtrqaDataT = Controller::WtgtrqaData<RealT, IdxT>;
      using WtgptaDataT = Controller::WtgptaData<RealT, IdxT>;
      using Hyg3DataT = Governor::Hyg3Data<RealT, IdxT>;
      using HygovrDataT = Governor::HygovrData<RealT, IdxT>;
      using Ieeeg3DataT = Governor::Ieeeg3Data<RealT, IdxT>;
      using IeesgoDataT = Governor::IeesgoData<RealT, IdxT>;
      using Isogov1DataT = Governor::Isogov1Data<RealT, IdxT>;
      using PidgovDataT = Governor::PidgovData<RealT, IdxT>;
      using TurcztDataT = Governor::TurcztData<RealT, IdxT>;
      using Urgs3tDataT = Governor::Urgs3tData<RealT, IdxT>;
      using W2301DataT = Governor::W2301Data<RealT, IdxT>;
      using WpidhyDataT = Governor::WpidhyData<RealT, IdxT>;
      using Wsieg1DataT = Governor::Wsieg1Data<RealT, IdxT>;
      using Esac1aDataT = Exciter::Esac1aData<RealT, IdxT>;
      using Esac3aDataT = Exciter::Esac3aData<RealT, IdxT>;
      using Esac4aDataT = Exciter::Esac4aData<RealT, IdxT>;
      using Esac5aDataT = Exciter::Esac5aData<RealT, IdxT>;
      using Esac7bDataT = Exciter::Esac7bData<RealT, IdxT>;
      using Esac8bDataT = Exciter::Esac8bData<RealT, IdxT>;
      using Esdc4bDataT = Exciter::Esdc4bData<RealT, IdxT>;
      using Esst1aDataT = Exciter::Esst1aData<RealT, IdxT>;
      using Esst2aDataT = Exciter::Esst2aData<RealT, IdxT>;
      using Esst3aDataT = Exciter::Esst3aData<RealT, IdxT>;
      using Esst5bDataT = Exciter::Esst5bData<RealT, IdxT>;
      using Esst6bDataT = Exciter::Esst6bData<RealT, IdxT>;
      using ExeliDataT = Exciter::ExeliData<RealT, IdxT>;
      using RexsDataT = Exciter::RexsData<RealT, IdxT>;
      using TexsDataT = Exciter::TexsData<RealT, IdxT>;
      using Maxex2DataT = Controller::Maxex2Data<RealT, IdxT>;
      using Pss2aDataT = Stabilizer::Pss2aData<RealT, IdxT>;
      using Pss4bDataT = Stabilizer::Pss4bData<RealT, IdxT>;
      using St2cutDataT = Stabilizer::St2cutData<RealT, IdxT>;
      using Stab2aDataT = Stabilizer::Stab2aData<RealT, IdxT>;
      using Stab4DataT = Stabilizer::Stab4Data<RealT, IdxT>;
      using Uel1DataT = Controller::Uel1Data<RealT, IdxT>;
      using GenPwTwoAxisDataT = GenPwTwoAxisData<RealT, IdxT>;
      using GenroeDataT = GenroeData<RealT, IdxT>;
      using GensaeDataT = GensaeData<RealT, IdxT>;
      using GentpfDataT = GentpfData<RealT, IdxT>;
      using GentpjDataT = GentpjData<RealT, IdxT>;
      using Cim5DataT = Cim5Data<RealT, IdxT>;
      using ExtlDataT = ExtlData<RealT, IdxT>;
      using IeelDataT = IeelData<RealT, IdxT>;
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
      std::vector<CstattDataT> cstatt;
      std::vector<RegccDataT> regcc;
      std::vector<Regfma1DataT> regfma1;
      std::vector<SvcwscDataT> svcwsc;
      std::vector<Wt4g1DataT> wt4g1;
      std::vector<WtgtaDataT> wtgta;
      std::vector<WtgaraDataT> wtgara;
      std::vector<WtgtrqaDataT> wtgtrqa;
      std::vector<WtgptaDataT> wtgpta;
      std::vector<Hyg3DataT> hyg3;
      std::vector<HygovrDataT> hygovr;
      std::vector<Ieeeg3DataT> ieeeg3;
      std::vector<IeesgoDataT> ieesgo;
      std::vector<Isogov1DataT> isogov1;
      std::vector<PidgovDataT> pidgov;
      std::vector<TurcztDataT> turczt;
      std::vector<Urgs3tDataT> urgs3t;
      std::vector<W2301DataT> w2301;
      std::vector<WpidhyDataT> wpidhy;
      std::vector<Wsieg1DataT> wsieg1;
      std::vector<Esac1aDataT> esac1a;
      std::vector<Esac3aDataT> esac3a;
      std::vector<Esac4aDataT> esac4a;
      std::vector<Esac5aDataT> esac5a;
      std::vector<Esac7bDataT> esac7b;
      std::vector<Esac8bDataT> esac8b;
      std::vector<Esdc4bDataT> esdc4b;
      std::vector<Esst1aDataT> esst1a;
      std::vector<Esst2aDataT> esst2a;
      std::vector<Esst3aDataT> esst3a;
      std::vector<Esst5bDataT> esst5b;
      std::vector<Esst6bDataT> esst6b;
      std::vector<ExeliDataT> exeli;
      std::vector<RexsDataT> rexs;
      std::vector<TexsDataT> texs;
      std::vector<Maxex2DataT> maxex2;
      std::vector<Pss2aDataT> pss2a;
      std::vector<Pss4bDataT> pss4b;
      std::vector<St2cutDataT> st2cut;
      std::vector<Stab2aDataT> stab2a;
      std::vector<Stab4DataT> stab4;
      std::vector<Uel1DataT> uel1;
      std::vector<GenPwTwoAxisDataT> genpwtwoaxis;
      std::vector<GenroeDataT> genroe;
      std::vector<GensaeDataT> gensae;
      std::vector<GentpfDataT> gentpf;
      std::vector<GentpjDataT> gentpj;
      std::vector<Cim5DataT> cim5;
      std::vector<ExtlDataT> extl;
      std::vector<IeelDataT> ieel;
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
      visit(Converter::CSTATT_MANIFEST, systems.cstatt...);
      visit(Converter::REGCC_MANIFEST, systems.regcc...);
      visit(Converter::REGFMA1_MANIFEST, systems.regfma1...);
      visit(Converter::SVCWSC_MANIFEST, systems.svcwsc...);
      visit(Converter::WT4G1_MANIFEST, systems.wt4g1...);
      visit(Governor::WTGTA_MANIFEST, systems.wtgta...);
      visit(Controller::WTGARA_MANIFEST, systems.wtgara...);
      visit(Controller::WTGTRQA_MANIFEST, systems.wtgtrqa...);
      visit(Controller::WTGPTA_MANIFEST, systems.wtgpta...);
      visit(Governor::HYG3_MANIFEST, systems.hyg3...);
      visit(Governor::HYGOVR_MANIFEST, systems.hygovr...);
      visit(Governor::IEEEG3_MANIFEST, systems.ieeeg3...);
      visit(Governor::IEESGO_MANIFEST, systems.ieesgo...);
      visit(Governor::ISOGOV1_MANIFEST, systems.isogov1...);
      visit(Governor::PIDGOV_MANIFEST, systems.pidgov...);
      visit(Governor::TURCZT_MANIFEST, systems.turczt...);
      visit(Governor::URGS3T_MANIFEST, systems.urgs3t...);
      visit(Governor::W2301_MANIFEST, systems.w2301...);
      visit(Governor::WPIDHY_MANIFEST, systems.wpidhy...);
      visit(Governor::WSIEG1_MANIFEST, systems.wsieg1...);
      visit(Exciter::ESAC1A_MANIFEST, systems.esac1a...);
      visit(Exciter::ESAC3A_MANIFEST, systems.esac3a...);
      visit(Exciter::ESAC4A_MANIFEST, systems.esac4a...);
      visit(Exciter::ESAC5A_MANIFEST, systems.esac5a...);
      visit(Exciter::ESAC7B_MANIFEST, systems.esac7b...);
      visit(Exciter::ESAC8B_MANIFEST, systems.esac8b...);
      visit(Exciter::ESDC4B_MANIFEST, systems.esdc4b...);
      visit(Exciter::ESST1A_MANIFEST, systems.esst1a...);
      visit(Exciter::ESST2A_MANIFEST, systems.esst2a...);
      visit(Exciter::ESST3A_MANIFEST, systems.esst3a...);
      visit(Exciter::ESST5B_MANIFEST, systems.esst5b...);
      visit(Exciter::ESST6B_MANIFEST, systems.esst6b...);
      visit(Exciter::EXELI_MANIFEST, systems.exeli...);
      visit(Exciter::REXS_MANIFEST, systems.rexs...);
      visit(Exciter::TEXS_MANIFEST, systems.texs...);
      visit(Controller::MAXEX2_MANIFEST, systems.maxex2...);
      visit(Stabilizer::PSS2A_MANIFEST, systems.pss2a...);
      visit(Stabilizer::PSS4B_MANIFEST, systems.pss4b...);
      visit(Stabilizer::ST2CUT_MANIFEST, systems.st2cut...);
      visit(Stabilizer::STAB2A_MANIFEST, systems.stab2a...);
      visit(Stabilizer::STAB4_MANIFEST, systems.stab4...);
      visit(Controller::UEL1_MANIFEST, systems.uel1...);
      visit(GENPWTWOAXIS_MANIFEST, systems.genpwtwoaxis...);
      visit(GENROE_MANIFEST, systems.genroe...);
      visit(GENSAE_MANIFEST, systems.gensae...);
      visit(GENTPF_MANIFEST, systems.gentpf...);
      visit(GENTPJ_MANIFEST, systems.gentpj...);
      visit(CIM5_MANIFEST, systems.cim5...);
      visit(EXTL_MANIFEST, systems.extl...);
      visit(IEEL_MANIFEST, systems.ieel...);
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
