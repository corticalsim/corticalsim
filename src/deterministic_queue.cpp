#include "deterministic_queue.hpp"
#include "system.hpp"
#include "types.hpp"

DeterministicQueue::DeterministicQueue(double (System::*dt_func)(double), double (System::*td_func)(double)):
    current_base(0),
    distance_time_conversion_function(dt_func),
    time_distance_conversion_function(td_func)
{
    // do not use the system pointer here, as it has not been initialized
    value_cache[0] = 0;
}

double DeterministicQueue::first_event_time(System* system)
{
    DeterministicEvent event = queue.top();

#ifdef DBG_ASSERT
    if (event.eventTimeDist - currentBase < -ZERO_CUTOFF)
    {
        cerr << "Queueing error: first event is in the past.\n";
        cerr << "index=" << event.infoIdx << ", global type=" << event.global_type << "\n";
        exit(-1);
    }
#endif

#ifdef DBG_ACID_TEST
    double diff = (system->*timeDistanceConversionFunction)(
                  (system->*distanceTimeConversionFunction)(event.eventTimeDist - currentBase))
                  - (event.eventTimeDist - currentBase);
    if (std::abs(diff) > 10 * ZERO_CUTOFF)
    {
        cerr << "Inversion problem! difference=" << diff << "\n";
    }
#endif

    return system->system_time + (system->*distance_time_conversion_function)(event.event_time_dist - current_base);
}

void DeterministicQueue::flush(int current_time_tag)
{
    // flush queue
    while (!queue.empty())
    {
        queue.pop();
    }

    current_base = 0;
    value_cache[current_time_tag] = 0;
}

DeterministicEvent DeterministicQueue::pop()
{
    // get a deterministic event from top of the queue
    DeterministicEvent event = queue.top();
    queue.pop();

    return event;
}

void DeterministicQueue::advance_time(System* system, double t)
{
    // get advanced in time
    current_base += (system->*time_distance_conversion_function)(t - system->system_time);
}

void DeterministicQueue::store_time(int tag) { value_cache[tag] = current_base; }

void DeterministicQueue::push_global(double timedist, GlobalEventType type)
{
    // store a new global event into the queue
    queue.emplace(DeterministicEvent{ .event_time_dist = timedist, .info_idx = -1, .global_type = type });
}

EventTrackingTag DeterministicQueue::push_deterministic(double timedist,
                                                        EventDescriptor::Index idx,
                                                        EventTrackingTag event_tag)
{
    DeterministicEvent event{ .event_time_dist = timedist, .info_idx = idx, .tag = event_tag };
    // store a new deterministic event into the queue
    queue.push(event);
    return event.tag;
}
