#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "AnalysisUtilities.hpp"
#include "CoSimOptions.hpp"
#include <zmq.hpp>
#ifdef GRIDKIT_COSIM_ARCADE
#include "ArcadeClient.hpp"
#endif

namespace GridKit
{
  namespace CoSim
  {
    using json = nlohmann::json;

    /**
     * @brief Deserialize inputs from a JSON ZeroMQ message.
     *
     * @param[in] message Message to deserialize inputs from.
     * @param[in] real_tag Tag for the real value provided over ZeroMQ.
     * @param[in] imag_tag Tag for the imaginary value provided over ZeroMQ.
     *
     * @return Deserialized pair of real, imaginary inputs provided over
     *         ZeroMQ.
     */
    inline std::pair<double, double> decode(const std::string& message,
                                            const std::string& real_tag,
                                            const std::string& imag_tag)
    {
      const auto data  = json::parse(message);
      auto       value = [&](const std::string& tag)
      {
        if (!data.is_object() || !data.contains(tag) || !data.at(tag).is_number())
        {
          throw std::invalid_argument("Expected numeric JSON input: " + tag);
        }
        const auto result = data.at(tag).get<double>();
        if (!std::isfinite(result))
        {
          throw std::invalid_argument("Non-finite JSON input: " + tag);
        }
        return result;
      };
      return {value(real_tag), value(imag_tag)};
    }

    /**
     * @brief Serialize outputs for a JSON ZeroMQ message.
     *
     * @param[in] values Pair of real, imaginary values to associate with the
     *                   provided tags for the message.
     * @param[in] real_tag Tag for the real value.
     * @param[in] imag_tag Tag for the imaginary value.
     *
     * @return Serialized JSON for the real, imaginary outputs.
     */
    inline std::string encode(const std::pair<double, double>& values,
                              const std::string&               real_tag,
                              const std::string&               imag_tag)
    {
      if (!std::isfinite(values.first) || !std::isfinite(values.second))
      {
        throw std::runtime_error("Cannot send non-finite co-simulation output");
      }
      return json{{real_tag, values.first}, {imag_tag, values.second}}.dump();
    }

    /**
     * @brief Run a cosimulation.
     *
     * @param[in] argc Argument count.
     * @param[in] argv Argument value array.
     * @param[in] server Whether or not this peer is the server.
     *
     * @return Return code to exit the process with.
     */
    inline int run(int argc, const char* argv[], bool server)
    {
      using ScalarT = double;
      using IdxT    = std::size_t;
      using Log     = Utilities::Logger;
      // Print summaries, such as the run time, without lowering a higher verbosity
      Log::raiseVerbosity(Log::SUMMARY);
      const std::string role = server ? "Co-simulation server" : "Co-simulation client";
      try
      {
        const auto start = std::clock();
        if (argc != 2)
        {
          throw std::invalid_argument(std::string("Usage: ") + argv[0] + " <study.solver.json>");
        }
        auto       input      = json::parse(PhasorDynamics::openFile(argv[1]));
        const auto connection = takeConnection(input);
        const auto bus_id     = connection.at("bus").get<IdxT>();
        const auto study      = PhasorDynamics::parseStudyData(argv[1], input);
        if (!study.partition_file.empty())
        {
          throw std::invalid_argument("Supply a separate system model per peer, without partition_file");
        }
        const auto dt       = study.dt_monitor;
        const auto tf       = study.tmax;
        double     previous = 0.0;
        for (const auto& event : study.events)
        {
          if (!(event.time >= previous && event.time <= tf))
          {
            throw std::invalid_argument("Events must be ordered and within [0, tmax]");
          }
          previous = event.time;
        }
        const auto timeout = connection.value("timeout_ms", 10000);
        if (!std::isfinite(dt) || dt <= 0.0
            || !std::isfinite(tf) || tf <= 0.0
            || timeout <= 0)
        {
          throw std::invalid_argument(
              "dt_monitor, tmax, and timeout must be finite and positive");
        }
        if (tf / dt >= std::numeric_limits<int>::max())
        {
          throw std::invalid_argument("Too many co-simulation steps");
        }
        const auto transport = connection.value("transport", "zmq");
        if (transport != "zmq" && transport != "arcade")
        {
          throw std::invalid_argument("Expected transport zmq or arcade");
        }
        if (server && transport == "arcade")
        {
          throw std::invalid_argument("ARCADE uses CoSimClient for shared memory and CoSimServer for ZeroMQ");
        }
#ifndef GRIDKIT_COSIM_ARCADE
        if (transport == "arcade")
        {
          throw std::invalid_argument("ARCADE transport requires Unix");
        }
#endif
        const auto prefix               = std::to_string(bus_id) + "_";
        const auto voltage              = prefix + "vr," + prefix + "vi";
        const auto current              = prefix + "ir," + prefix + "ii";
        const auto [in_real, in_imag]   = tagNames(connection.value("inputs", server ? voltage : current));
        const auto [out_real, out_imag] = tagNames(connection.value("outputs", server ? current : voltage));
        if (in_real.empty() || in_imag.empty() || out_real.empty() || out_imag.empty()
            || in_real == in_imag || out_real == out_imag)
        {
          throw std::invalid_argument(
              "Each JSON tag pair must contain distinct, nonempty names");
        }

        const auto&                                data = study.model_data;
        PhasorDynamics::SystemModel<ScalarT, IdxT> sys(data);
        if (study.state)
        {
          sys.applyState(*study.state);
        }
        auto* bus    = sys.getBus(bus_id);
        auto  output = [&]() -> std::pair<double, double>
        {
          return server ? std::pair{bus->Ir(), bus->Ii()} : std::pair{bus->Vr(), bus->Vi()};
        };
        const auto [real_id, imag_id] = inputSignalIds(data, bus_id, server);
        auto* real_input              = sys.getSignalConnector(real_id);
        auto* imag_input              = sys.getSignalConnector(imag_id);
        if (real_input == imag_input)
        {
          throw std::invalid_argument("Input signals must have distinct IDs");
        }
        ScalarT real{}, imag{};
        IdxT    real_index{INVALID_INDEX<IdxT>}, imag_index{INVALID_INDEX<IdxT>};
        real_input->link(&real, &real_index);
        imag_input->link(&imag, &imag_index);
#ifdef GRIDKIT_COSIM_ARCADE
        std::optional<ArcadeClient> arcade;
        if (transport == "arcade")
        {
          arcade.emplace(std::array{in_real, in_imag},
                         std::array{out_real, out_imag},
                         dt,
                         timeout);
        }
#endif
        std::optional<zmq::context_t> context;
        std::optional<zmq::socket_t>  socket;
        if (transport == "zmq")
        {
          context.emplace();
          socket.emplace(*context, server ? zmq::socket_type::rep : zmq::socket_type::req);
          socket->set(zmq::sockopt::linger, server ? timeout : 0);
          socket->set(zmq::sockopt::rcvtimeo, timeout);
          socket->set(zmq::sockopt::sndtimeo, timeout);
          if (server)
          {
            socket->bind(connection.at("address").get<std::string>());
          }
          else
          {
            socket->connect(connection.at("address").get<std::string>());
          }
        }
        auto send = [&]([[maybe_unused]] double time)
        {
#ifdef GRIDKIT_COSIM_ARCADE
          if (arcade)
          {
            arcade->send(output(), time);
            return;
          }
#endif
          const auto message = encode(output(), out_real, out_imag);
          if (!socket->send(zmq::buffer(message), zmq::send_flags::none))
          {
            throw std::runtime_error("Co-simulation send timed out");
          }
        };
        auto receive = [&]([[maybe_unused]] double time)
        {
#ifdef GRIDKIT_COSIM_ARCADE
          if (arcade)
          {
            std::tie(real, imag) = arcade->receive(time);
            return;
          }
#endif
          zmq::message_t message;
          if (!socket->recv(message, zmq::recv_flags::none))
          {
            throw std::runtime_error("Co-simulation receive timed out");
          }
          std::tie(real, imag) = decode(message.to_string(), in_real, in_imag);
        };
        if (server)
        {
          receive(0.0);
        }
        if (!study.output_file.empty())
        {
          sys.addMonitorSink({.format    = study.output_format,
                              .file_name = study.output_file.string(),
                              .delim     = study.output_delim,
                              .layout    = study.output_layout});
        }
        sys.allocate();
        AnalysisManager::Sundials::Ida<ScalarT, IdxT> ida(&sys);
        ida.setTolerance(study.rel_tol, study.abs_tol);
        ida.setFixedStep(study.dt_fixed);
        ida.setMaxSteps(study.max_steps);
        ida.setMaxOrder(study.max_order);
        ida.setConsistentICType(study.consistent_ic_type);
        // The exchanged signals are piecewise constant, so the algebraic
        // variables jump at every exchange. Excluding them from the local error
        // test lets IDA continue through the jumps without a restart.
        ida.setSuppressAlgebraicErrors(true);
        ida.configureSimulation();
        const auto steps = std::max(1, ida.getStepCount(tf, dt));

        // The server has its input before it integrates. The client waits for the
        // server's initial current injection below, and then initializes, so
        // that its t = 0 state and monitor output are consistent with it.
        if (server)
        {
          ida.initializeSimulation(0.0);
        }
        sys.evaluateResidual();
#ifdef GRIDKIT_COSIM_ARCADE
        if (arcade)
        {
          arcade->start(output());
        }
#endif
        send(0.0);
        if (!server)
        {
          receive(0.0);
          ida.initializeSimulation(0.0);
        }
        auto event = study.events.begin();
        for (int step = 0; step < steps; ++step)
        {
          auto       t      = step * dt;
          const auto target = step + 1 == steps ? tf : (step + 1) * dt;
          if (server)
          {
            receive(target);
          }
          const auto epsilon = std::numeric_limits<double>::epsilon() * std::max(1.0, target);
          auto       advance = [&](double end)
          {
            if (end > t + epsilon)
            {
              ida.setStopTime(end);
              ida.runSimulationStep(end, end - t, 1, 1, [&](double)
                                    { sys.evaluateResidual(); });
              t = end;
            }
          };
          while (event != study.events.end() && event->time < target - epsilon)
          {
            advance(std::min(event->time, target));
            applyEvent(sys, *event++);
            ida.initializeSimulation(t);
            sys.evaluateResidual();
          }
          advance(target);
          // The client sends its voltage before applying events at the
          // exchange time, while the server returns its current after applying
          // them. This way a disturbance on either side takes effect at the
          // exchange where it occurs, and not one exchange later.
          if (!server)
          {
            send(target);
            receive(target);
          }
          while (event != study.events.end() && event->time <= target + epsilon)
          {
            applyEvent(sys, *event++);
            ida.initializeSimulation(t);
            sys.evaluateResidual();
          }
          if (server)
          {
            send(target);
          }
        }
        sys.stopMonitor();

        // Compare the monitor output to the reference solution
        const auto status = PhasorDynamics::checkErrors(study);

        Log::summary() << role << " complete in "
                       << static_cast<double>(std::clock() - start) / CLOCKS_PER_SEC
                       << " seconds\n";
        Log::summary() << role << " reached t = " << tf << '\n';
        if (study.output_file.empty() || study.reference_file.empty())
        {
          Log::summary() << role << ": the solution was not compared to a reference\n";
        }
        else
        {
          Log::summary() << role << ": the solution "
                         << (status ? "meets" : "does NOT meet")
                         << " the accuracy criterion (error_tolerance) against "
                         << study.reference_file.string() << '\n';
        }
        return status.get();
      }
      catch (const std::exception& error)
      {
        Log::error() << "Co-simulation: " << error.what() << '\n';
        return 1;
      }
    }
  } // namespace CoSim
} // namespace GridKit
