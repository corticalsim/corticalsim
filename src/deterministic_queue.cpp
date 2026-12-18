#include "deterministic_queue.hpp"
#include "system.hpp"

DeterministicQueue::DeterministicQueue(System* s, double (System::*dt_func)(double), double (System::*td_func)(double)):
    system(s),
    current_base(0),
    distance_time_conversion_function(dt_func),
    time_distance_conversion_function(td_func)
{
    // do not use the system pointer here, as it has not been initialized
    value_cache[0] = 0;
}

double DeterministicQueue::first_event_time()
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

void DeterministicQueue::flush()
{
    // flush queue
    while (!queue.empty())
    {
        queue.pop();
    }

    current_base = 0;
    value_cache[system->current_time_tag] = 0;

    return;
}

DeterministicEvent DeterministicQueue::pop()
{
    // get a deterministic event from top of the queue
    DeterministicEvent event = queue.top();
    queue.pop();

    return event;
}

bool DeterministicQueue::empty() { return queue.empty(); }

void DeterministicQueue::advance_time(double t)
{
    // get advanced in time
    current_base += (system->*time_distance_conversion_function)(t - system->system_time);
    return;
}

void DeterministicQueue::store_time(int tag)
{
    value_cache[tag] = current_base;
    return;
}

void DeterministicQueue::push_global(double timedist, GlobalEventType type)
{
    DeterministicEvent event;
    event.info_idx = -1;
    event.event_time_dist = timedist;
    event.global_type = type;

    // store a new global event into the queue
    queue.push(event);
    return;
}

EventTrackingTag DeterministicQueue::push_deterministic(double timedist, EventDescriptor::Index idx)
{
    DeterministicEvent event;
    event.info_idx = idx;
    event.event_time_dist = timedist;
    event.tag = system->get_event_tag();

    // store a new deterministic event into the queue
    queue.push(event);
    return event.tag;
}
