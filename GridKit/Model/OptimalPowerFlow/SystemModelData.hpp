/**
 * @file SystemModelData.hpp
 * @brief Data of an optimal power flow system model.
 */

#pragma once

#include <cstddef>
#include <filesystem>
#include <istream>
#include <vector>

#include <GridKit/Model/OptimalPowerFlow/Branch/BranchData.hpp>
#include <GridKit/Model/OptimalPowerFlow/Bus/BusData.hpp>
#include <GridKit/Model/OptimalPowerFlow/Generator/GeneratorData.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/LoadData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Controller/REECB/ReecbData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Controller/REPCA/RepcaData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Converter/REGCA/RegcaData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/ESDC1A/Esdc1aData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/IEEET1/Ieeet1Data.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/SCRX/ScrxData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/SEXS-PTI/SexsPtiData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/GASTPTI/GastPtiData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/HYGOV/HygovData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENROU/GenrouData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENSAL/GensalData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GenClassical/GenClassicalData.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Stabilizer/IEEEST/IeeestData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Data of an optimal power flow system
    template <typename real_type = double, typename index_type = size_t>
    struct SystemModelData
    {
      using RealT             = real_type;
      using IdxT              = index_type;
      using BusDataT          = BusData<RealT, IdxT>;
      using BranchDataT       = BranchData<RealT, IdxT>;
      using GeneratorDataT    = GeneratorData<RealT, IdxT>;
      using LoadDataT         = LoadData<RealT, IdxT>;
      using GenrouDataT       = PhasorSteadyState::GenrouData<RealT, IdxT>;
      using GensalDataT       = PhasorSteadyState::GensalData<RealT, IdxT>;
      using GenClassicalDataT = PhasorSteadyState::GenClassicalData<RealT, IdxT>;
      using Tgov1DataT        = PhasorSteadyState::Tgov1Data<RealT, IdxT>;
      using GastPtiDataT      = PhasorSteadyState::GastPtiData<RealT, IdxT>;
      using HygovDataT        = PhasorSteadyState::HygovData<RealT, IdxT>;
      using SexsPtiDataT      = PhasorSteadyState::SexsPtiData<RealT, IdxT>;
      using Ieeet1DataT       = PhasorSteadyState::Ieeet1Data<RealT, IdxT>;
      using Esdc1aDataT       = PhasorSteadyState::Esdc1aData<RealT, IdxT>;
      using ScrxDataT         = PhasorSteadyState::ScrxData<RealT, IdxT>;
      using IeeestDataT       = PhasorSteadyState::IeeestData<RealT, IdxT>;
      using RegcaDataT        = PhasorSteadyState::RegcaData<RealT, IdxT>;
      using ReecbDataT        = PhasorSteadyState::ReecbData<RealT, IdxT>;
      using RepcaDataT        = PhasorSteadyState::RepcaData<RealT, IdxT>;

      RealT va_base{100.0e6}; ///< System power base in VA

      std::vector<BusDataT>          bus;
      std::vector<BranchDataT>       branch;
      std::vector<GeneratorDataT>    generator;
      std::vector<LoadDataT>         load;
      std::vector<GenrouDataT>       genrou;
      std::vector<GensalDataT>       gensal;
      std::vector<GenClassicalDataT> genclassical;
      std::vector<Tgov1DataT>        tgov1;
      std::vector<GastPtiDataT>      gastpti;
      std::vector<HygovDataT>        hygov;
      std::vector<SexsPtiDataT>      sexspti;
      std::vector<Ieeet1DataT>       ieeet1;
      std::vector<Esdc1aDataT>       esdc1a;
      std::vector<ScrxDataT>         scrx;
      std::vector<IeeestDataT>       ieeest;
      std::vector<RegcaDataT>        regca;
      std::vector<ReecbDataT>        reecb;
      std::vector<RepcaDataT>        repca;
    };

    /**
     * @brief System data from a JSON case
     *
     * @throw nlohmann::json::exception for a missing or mistyped value, and
     * std::invalid_argument for an unknown device class, parameter, or port
     */
    SystemModelData<double, size_t> parseSystemModelData(std::istream& stream);
    SystemModelData<double, size_t> parseSystemModelData(const std::filesystem::path& file);
  } // namespace OptimalPowerFlow
} // namespace GridKit
