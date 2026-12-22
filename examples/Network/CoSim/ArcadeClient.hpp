#pragma once

#include <semaphore.h>

#include <array>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <utility>

#include <sys/shm.h>

namespace GridKit
{
  namespace CoSim
  {
    /**
     * @brief Simulator side of the ARCADE Unix DataBroker IPC protocol.
     */
    class ArcadeClient
    {
    public:
      using Tags = std::array<std::string, 2>;

      /**
       * @brief Constructor for @ref ArcadeClient.
       *
       * @param[in] inputs Tags to associate with the inputs.
       * @param[in] outputs Tags to associate with the outputs.
       * @param[in] dt Simulation time interval.
       * @param[in] timeout_ms Milliseconds after which to timeout when waiting
       *                       for the broker.
       */
      ArcadeClient(const Tags& inputs,
                   const Tags& outputs,
                   double      dt,
                   int         timeout_ms)
        : stop_(open("/stop")),
          announce_(open("/msg")),
          publish_(open("/pp_sem")),
          update_(open("/up_sem")),
          timeout_(timeout_ms)
      {
        validateTags(inputs);
        validateTags(outputs);
        published_ = attach<Points>(10618);
        updated_   = attach<Points>(10619);
        metadata_  = attach<Metadata>(10620);
        initialize(*published_, outputs, 0.0);
        initialize(*updated_, inputs, arcade_initial_value);
        *metadata_ = {2, 2, dt};
      }

      ~ArcadeClient()
      {
        if (announced_)
        {
          sem_post(stop_.get());
        }
      }

      /**
       * @brief Announce definitions and wait for the broker.
       *
       * @param[in] values Output values to publish for the initial time.
       */
      void start(const std::pair<double, double>& values)
      {
        setPublished(values, 0.0);
        post(announce_.get(), "Announcing ARCADE metadata");
        announced_ = true;
        waitForUpdate();
      }

      /**
       * @brief Publish outputs.
       *
       * @param[in] values Output values to publish.
       * @param[in] time Simulation time to publish for.
       */
      void send(const std::pair<double, double>& values, double time)
      {
        setPublished(values, time);
        post(publish_.get(), "Publishing ARCADE output");
      }

      /**
       * @brief Wait for the broker to supply both inputs.
       *
       * @param[in] time Simulation time to wait for an update at.
       *
       * @return Input values from the broker.
       */
      std::pair<double, double> receive(double time)
      {
        waitForUpdate();
        for (const auto& point : *updated_)
        {
          if (!std::isfinite(point.value)
              || point.value == arcade_initial_value
              || !std::isfinite(point.time)
              // NOTE: time is a double, so we should compare with some
              //       tolerance. 1e-12 is likely reasonable
              // TODO: determine if it should be tighter or looser
              || std::abs(point.time - time) >= 1e-12)
          {
            throw std::runtime_error(
                std::string("Missing, invalid, or stale ARCADE input: ")
                + point.name);
          }
        }
        return {(*updated_)[0].value, (*updated_)[1].value};
      }

    private:
      /**
       * @brief Simulation data for shared memory.
       */
      struct Point
      {
        /**
         * @brief Name of the value.
         */
        char name[128];

        /**
         * @brief Type of the value.
         */
        char type[50];

        /**
         * @brief Value.
         */
        double value;

        /**
         * @brief Simulation time at which the value was recorded.
         */
        double time;
      };

      /**
       * @brief Simulation metadata for shared memory.
       */
      struct Metadata
      {
        /**
         * @brief Number of publish points.
         */
        int published;

        /**
         * @brief Number of update points.
         */
        int updated;

        /**
         * @brief Duration between simulation timestamps.
         */
        double time_step;
      };

      /**
       * @brief ARCADE's unset value default.
       */
      static constexpr double arcade_initial_value = -1.0e14;

      static void post(sem_t* semaphore, const char* operation)
      {
        if (sem_post(semaphore) == -1)
        {
          throw std::system_error(errno, std::generic_category(), operation);
        }
      }

      /**
       * @brief Semaphore deleter.
       *
       * Closes a semaphore handle upon destruction. For use with
       * @ref std::unique_ptr.
       */
      struct CloseSemaphore
      {
        void operator()(sem_t* handle) const
        {
          sem_close(handle);
        }
      };

      /**
       * @brief Alias of a unique pointer wrapping a semaphore handle with its
       *        deleter.
       */
      using Semaphore = std::unique_ptr<sem_t, CloseSemaphore>;

      /**
       * @brief Open a semaphore.
       *
       * @param[in] name Name of the semaphore to open.
       *
       * @return Handle to the opened semaphore.
       */
      static Semaphore open(const char* name)
      {
        auto* handle = sem_open(name, 0);
        if (handle == SEM_FAILED)
        {
          throw std::system_error(errno,
                                  std::generic_category(),
                                  std::string("Opening ARCADE semaphore ") + name);
        }
        return Semaphore(handle);
      }

      /**
       * @brief Shared memory deleter.
       *
       * Detaches shared memory upon destruction. For use with
       * @ref std::unique_ptr.
       */
      struct Detach
      {
        void operator()(const void* address) const
        {
          shmdt(address);
        }
      };

      /**
       * @brief Alias of a unique pointer wrapping shared memory with its deleter.
       */
      template <typename T>
      using SharedMemory = std::unique_ptr<T, Detach>;

      /**
       * @brief Attach shared memory by a key.
       *
       * @param[in] key Key of the shared memory to open.
       *
       * @returns Pointer to shared memory.
       */
      template <typename T>
      static SharedMemory<T> attach(key_t key)
      {
        const int id = shmget(key, sizeof(T), IPC_CREAT | 0600);
        if (id == -1)
        {
          throw std::system_error(errno,
                                  std::generic_category(),
                                  "Opening ARCADE shared memory");
        }

        auto* address = shmat(id, nullptr, 0);
        if (address == reinterpret_cast<void*>(-1))
        {
          throw std::system_error(errno,
                                  std::generic_category(),
                                  "Attaching ARCADE shared memory");
        }
        return SharedMemory<T>(static_cast<T*>(address));
      }

      /**
       * @brief Alias for an array of points.
       */
      using Points = std::array<Point, 2>;

      /**
       * @brief Validate ARCADE tags, throwing an exception otherwise.
       *
       * @param[in] tags Tags to validate.
       */
      static void validateTags(const Tags& tags)
      {
        for (const auto& tag : tags)
        {
          if (tag.size() >= sizeof(Point::name)
              || tag.find_first_of(" \t\n\r\f\v,;:") != std::string::npos)
          {
            throw std::invalid_argument("Invalid ARCADE tag: " + tag);
          }
        }
      }

      /**
       * @brief Initialize a set of points with tags and an initial value.
       *
       * @param[out] points Points to initialize.
       * @param[in] tags Tags providing labels for the points.
       * @param[in] initial_value Initial value for the points.
       */
      static void initialize(Points& points, const Tags& tags, double initial_value)
      {
        points = {};
        for (std::size_t i = 0; i < points.size(); ++i)
        {
          std::memcpy(points[i].name, tags[i].c_str(), tags[i].size() + 1);
          std::strcpy(points[i].type, "DOUBLE");
          points[i].value = initial_value;
        }
      }

      /**
       * @brief Write values to shared memory.
       *
       * @param[in] values Values to write.
       * @param[in] time Associated simulation time of the values.
       */
      void setPublished(const std::pair<double, double>& values, double time)
      {
        if (!std::isfinite(values.first) || !std::isfinite(values.second))
        {
          throw std::runtime_error("Cannot send non-finite co-simulation output");
        }
        (*published_)[0].value = values.first;
        (*published_)[1].value = values.second;
        for (auto& point : *published_)
        {
          point.time = time;
        }
      }

      /**
       * @brief Attempt to acquire a semaphore without blocking.
       *
       * @param[in] semaphore Semaphore to acquire.
       * @param[in] operation Associated operation waiting on the semaphore,
       *                      used for an error message if waiting fails with
       *                      an error other than EINTR or EAGAIN.
       *
       * @return Whether or not the semaphore was acquired.
       */
      static bool tryWait(sem_t* semaphore, const char* operation)
      {
        if (sem_trywait(semaphore) == 0)
        {
          return true;
        }
        if (errno == EAGAIN || errno == EINTR)
        {
          return false;
        }
        throw std::system_error(errno, std::generic_category(), operation);
      }

      /**
       * @brief Wait for an update from ARCADE.
       */
      void waitForUpdate()
      {
        using namespace std::chrono_literals;
        const auto deadline = std::chrono::steady_clock::now() + timeout_;
        for (;;)
        {
          if (tryWait(stop_.get(), "Checking ARCADE stop signal"))
          {
            post(stop_.get(), "Restoring ARCADE stop signal");
            throw std::runtime_error("ARCADE DataBroker stopped before the exchange completed");
          }
          if (tryWait(update_.get(), "Waiting for ARCADE update"))
          {
            return;
          }
          if (std::chrono::steady_clock::now() >= deadline)
          {
            throw std::runtime_error("ARCADE update timed out");
          }
          std::this_thread::sleep_for(1ms);
        }
      }

      /**
       * @brief Semaphore indicating if the simulation has been terminated.
       */
      Semaphore stop_;

      /**
       * @brief Semaphore used to notify the broker that metadata and signal
       *        definitions have been populated.
       */
      Semaphore announce_;

      /**
       * @brief Semaphore used to notify the broker that new output values have
       *        been published.
       */
      Semaphore publish_;

      /**
       * @brief Semaphore used to notify the simulator that the broker has
       *        completed initialization or supplied new input values.
       */
      Semaphore update_;

      /**
       * @brief Timeout for broker updates.
       */
      std::chrono::milliseconds timeout_;

      /**
       * @brief Storage for signals provided to the broker.
       */
      SharedMemory<Points> published_;

      /**
       * @brief Storage for signals provided by the broker.
       */
      SharedMemory<Points> updated_;

      /**
       * @brief Description of input and output values.
       */
      SharedMemory<Metadata> metadata_;

      /**
       * @brief Whether or not the client has announced itself to the broker.
       */
      bool announced_{false};
    };
  } // namespace CoSim
} // namespace GridKit
