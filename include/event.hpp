#ifndef EVENT_HPP
#define EVENT_HPP

#include "types.hpp"

// forward declaration
class DeterministicQueue;

/// \brief microtubule-side interface to the event queues.
/// The EventDescriptor stores information about the upcoming event, and is
/// used as an entry-point for the event handler when this event is
/// executed. Every microtubule has three of these objects: one on every tip
/// and one to keep track of 'ev_disappear' events, when the two tips
/// annihilate each other.
/// \class EventDescriptor
class EventDescriptor
{

  public:

    using Index = int;
    /// index of this object in the EventDescriptorMap (necessary for removal)
    Index index;
    Microtubule* const mt;

    // type of queued event
    DeterministicEventType type;

    // associated tracking tag (for validity testing)
    EventTrackingTag tag;

    // inverse velocity (with respect to the event clock defined in the queue)
    double distance_scale_factor;
    DeterministicQueue* queue;
    EventDescriptor(Microtubule*, DeterministicQueue*, double);
    ~EventDescriptor();

    // resets the queue and velocity of the event timer
    void reinitialize(DeterministicQueue*, double);

    // pushes a deterministic event at a certain distance onto the queue
    void push_on_queue(double, DeterministicEventType);

    // invalidates the queued event
    void clear();
};

class DeterministicEvent
{
  public:

    double event_time_dist;

    // -1 indicates a global event
    EventDescriptor::Index info_idx;

    union
    {
        EventTrackingTag tag;
        GlobalEventType global_type;
    };

    // define the < operator for automatic sorting of events in the event queue
    // (nearest first)
    bool operator<(const DeterministicEvent& ev2) const { return event_time_dist > ev2.event_time_dist; }
};

#endif // EVENT_HPP
