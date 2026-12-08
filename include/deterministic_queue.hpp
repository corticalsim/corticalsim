#ifndef DETERMINISTIC_QUEUE
#define DETERMINISTIC_QUEUE

#include "types.hpp"
#include "event.hpp"
#include "parameters.hpp"

class DeterministicQueue
//'Smart' queue object that contains logic to transform to and from the system
// time.
{

  public:

    System* const system; // pointer to containing system
    DeterministicQueue(System*, double (System::*dt_func)(double), double (System::*td_func)(double));

    double current_pos()
    {
        return current_base; // returns the current 'distance'
    }

    /// \brief advances the parameters to the current system time
    void advance_time(double);
    /// \brief  store 'currentBase' in the cache at a given tag position
    /// \param tag position in the cache
    void store_time(int tag);

    double progression(int cache_pos) { return current_base - value_cache[cache_pos]; }

    // returns the progress of 'currentBase' relative to a given time tag
    double first_event_time(); // returns the system time of the first scheduled
                               // event
    DeterministicEvent pop();  // returns and removes the first scheduled event

    bool empty()
    {
        return queue.empty(); // checks whether the queue is empty
    }

    void flush();                              // empties the queue and resets currentBase
    void push_global(double, GlobalEventType); // pushes a global event onto the
                                               // queue at a certain distance
    // pushes a deterministic (MT) event onto the queue at a certain distance
    EventTrackingTag push_deterministic(double timedist, EventDescriptor::Index idx);

  private:

    friend class System;
    std::priority_queue<DeterministicEvent> queue; // the queue itself
    double current_base;                           // the current 'distance'
    double value_cache[POSITION_CACHE_SIZE];       // cache of previous 'distance' values
    double (System::* const distance_time_conversion_function)(double);
    // pointer to a function that converts a distance to a time
    double (System::* const time_distance_conversion_function)(double);
    // pointer to a function that converts a time to a distance
};

#endif // DETERMINISTIC_QUEUE
