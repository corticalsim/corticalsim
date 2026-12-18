#ifndef DETERMINISTIC_QUEUE
#define DETERMINISTIC_QUEUE

#include "types.hpp"
#include "event.hpp"
#include "parameters.hpp"
#include <array>

/// \class DeterministicQueue
/// \brief 'Smart' queue object that contains logic to transform to and from the system time.
class DeterministicQueue
{

  public:

    /// special constructors and asignement operators are explecetely deleted,
    /// since they were implied by the constant member variable.
    DeterministicQueue(const DeterministicQueue&) = default;
    DeterministicQueue(DeterministicQueue&&) = delete;
    DeterministicQueue& operator=(const DeterministicQueue&) = delete;
    DeterministicQueue& operator=(DeterministicQueue&&) = delete;

    DeterministicQueue(double (System::*dt_func)(double), double (System::*td_func)(double));

    [[nodiscard]] double current_pos() const { return current_base; }

    /// \brief advances the parameters to the current system time
    void advance_time(System* system, double t);
    /// \brief  store 'currentBase' in the cache at a given tag position
    /// \param tag position in the cache
    void store_time(int tag);

    double progression(int cache_pos) { return current_base - value_cache[cache_pos]; }

    /// \brief returns the progress of 'currentBase' relative to a given time tag
    /// \return the system time of the first scheduled event
    double first_event_time(System* system);
    /// \brief returns and removes the first scheduled event
    DeterministicEvent pop();

    /// \brief checks whether the queue is empty
    [[nodiscard]] bool empty() const { return queue.empty(); }

    /// \brief empties the queue and resets currentBase
    void flush(int current_time_tag);
    /// \brief pushes a global event onto the queue at a certain distance
    void push_global(double timedist, GlobalEventType type);
    /// \brief pushes a deterministic (MT) event onto the queue at a certain distance
    EventTrackingTag push_deterministic(double timedist, EventDescriptor::Index idx, EventTrackingTag event_tag);

    /// \brief returns the size of the underlaying queue
    [[nodiscard]] std::size_t size() const { return queue.size(); }

  private:

    /// the queue itself
    std::priority_queue<DeterministicEvent> queue;
    /// the current 'distance'
    double current_base;

    /// cache of previous 'distance' values
    std::array<double, POSITION_CACHE_SIZE> value_cache;
    double (System::* const distance_time_conversion_function)(double);
    /// pointer to a function that converts a distance to a time
    double (System::* const time_distance_conversion_function)(double);
    /// pointer to a function that converts a time to a distance
};

#endif // DETERMINISTIC_QUEUE
