#include "deterministic_queue.hpp"
#include "types.hpp"

DeterministicQueue::DeterministicQueue(const std::function<double(double)>& dt_func,
                                       const std::function<double(double)>& td_func):

    current_base(0),
    distance_time_conversion_function{ dt_func },
    time_distance_conversion_function{ td_func }
{

    std::ranges::fill(value_cache, 0.0);
}

double DeterministicQueue::first_event_time(double system_time)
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
    double diff = timeDistanceConversionFunction(distanceTimeConversionFunction(event.eventTimeDist - currentBase))
                  - (event.eventTimeDist - currentBase);
    if (std::abs(diff) > 10 * ZERO_CUTOFF)
    {
        cerr << "Inversion problem! difference=" << diff << "\n";
    }
#endif

    return system_time + distance_time_conversion_function(event.event_time_dist - current_base);
}

void DeterministicQueue::flush(int current_time_tag)
{
    // flush queue
    while (!queue.empty())
    {
        queue.pop();
    }

    current_base = 0;
    value_cache.at(current_time_tag) = 0;
}

DeterministicEvent DeterministicQueue::pop()
{
    // get a deterministic event from top of the queue
    DeterministicEvent event = queue.top();
    queue.pop();

    return event;
}

void DeterministicQueue::advance_time(double system_time, double t)
{

    current_base += time_distance_conversion_function(t - system_time);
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
