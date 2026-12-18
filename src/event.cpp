#include "event.hpp"
#include "system.hpp"
#include "deterministic_queue.hpp"

EventDescriptor::EventDescriptor(Microtubule* m, DeterministicQueue* q, double velocity):
    index(0),
    mt(m),
    type(DeterministicEventType::NONE),
    tag(-1),
    queue(q)
{
    // after creation, register the object as a valid event descriptor
    index = q->system->register_event_descriptor(this);

    if (std::abs(velocity) > ZERO_CUTOFF)
    {
        distance_scale_factor = 1.0 / velocity;
        return;
    }
    // ToDo (george): what is this code doing? there are redundandt if statements here
    if (velocity == 0.0)
    {
        distance_scale_factor = -VERY_LARGE;
        return;
    }
    if (velocity >= 0.0)
    {
        distance_scale_factor = VERY_LARGE;
        return;
    }
    distance_scale_factor = -VERY_LARGE;
}

EventDescriptor::~EventDescriptor()
{
    // unregister the event descriptor
    mt->system->unregister_event_descriptor(index);
}

void EventDescriptor::reinitialize(DeterministicQueue* q, double velocity)
{
    // re-initialize the event descriptor
    queue = q;
    if (std::abs(velocity) < 1. / ZERO_CUTOFF)
    {
        distance_scale_factor = 1.0 / velocity;
        return;
    }
    if (velocity >= 0.0)
    {
        distance_scale_factor = VERY_LARGE;
        return;
    }
    distance_scale_factor = -VERY_LARGE;
}

void EventDescriptor::push_on_queue(double dist, DeterministicEventType t)
{
#ifdef DBG_ASSERT
    if (dist * distanceScaleFactor < -0.0)
    {
        cerr << "DBG/ASSERT: ERROR: creating an event in the past.\n";
        cerr << "system time=" << mt->system->systemTime << ", reference time=" << queue->currentPos()
             << ", offset=" << dist * distanceScaleFactor << ", event type=" << t << ", tag=" << tag << ".\n";
    }
#endif

    type = t;

    // store deterministic event into the queue
    tag = queue->push_deterministic(queue->current_pos() + dist * distance_scale_factor, index);
    return;
}

void EventDescriptor::clear()
{
    // clear event descriptor
    tag = -1;
    type = DeterministicEventType::NONE;
    return;
}
