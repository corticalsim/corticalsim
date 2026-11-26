#ifndef INCLUDE_DLLIST_OLD_IMPL_HPP
#define INCLUDE_DLLIST_OLD_IMPL_HPP

#include <boost/pool/singleton_pool.hpp>
#include <new>
#include "types.hpp"

using namespace std;

// DLList Class v1.0
// Simon Tindemans, 1/4/2008
// The DLList class provides a doubly-linked list that gets around a number of problems
// with the STL list class:
// 1) The STL class always copies the elements on insertion. DLList initializes them 'on the spot',
// making it suitable for non-copyable classes.
// 2) The STL class does not allow for conversion from data pointers to list element iterators. The
// DLList class makes this possible, leading to easier deletion (no need to store/retrieve iterators) and
// list traversal from within objects.
// 3) When transferring elements (single-element splice), the STL list invalidates iterators. DLList
// allows one to transfer elements without invalidating pointers.

// The DLList list can be constructed using two types of list elements.
// First, the DLBaseItem class should be used as a base class for the individual list
// items. This has the advantage that the pointers to the list container elements and
// the individual objects are the same.

// The second method is using DLContainerItem objects. These objects contain an object
// of the type that is to be stored. This has the advantage that the objects don't need
// to be compiled for list use.

// Lists of objects of type T are declared as follows:
// DLList<T> name;  					[for DLBaseItem-derived classes]
// DLList<DLContainerItem<T> > name;	[for other classes]

template <class T, int AllocatorGranularity = 32>
class DLList
{
  private:

    int num_elements;
    // This class keeps a pointer to both the first and the last element.
    // This is not strictly necessary (first is enough), but this has the advantage
    // that elements can be inserted in the back and iterated over from the front of
    // the set. In the absence of deletions, this leads to a traversal of the elements
    // in the order of creation - and hopefully in the order of memory allocation.
    T* first_element;
    T* last_element;

    // definitions for the Boost memory pool
    // Currently, it uses a *non*-thread safe allocation mechanism (for speed) and a user-defined granularity
    struct PoolTag
    {
    };

    using MemPool = boost::singleton_pool<PoolTag,
                                          sizeof(T),
                                          boost::default_user_allocator_new_delete,
                                          boost::details::pool::null_mutex,
                                          AllocatorGranularity>;

    void unlink_element(T*);
    T* link_element(T*);

  public:

    DLList():
        num_elements(0),
        first_element(nullptr),
        last_element(nullptr) {};
    ~DLList();

    inline int size() { return num_elements; }

    inline T* first() { return first_element; }

    inline T* last() { return last_element; }

    inline T* next(T* el) { return el->nextElement; }

    inline T* previous(T* el) { return el->previousElement; }

    T* create();
    template <class Q>
    T* create(Q);
    template <class Q, class R>
    T* create(Q, R);
    template <class Q, class R, class S>
    T* create(Q, R, S);
    void remove(T*);
    void remove_all();
    void import(DLList<T, AllocatorGranularity>&, T*);
    void import_set(DLList<T, AllocatorGranularity>&, T*, T*);
};

template <class T, int I>
DLList<T, I>::~DLList()
{
    remove_all();
    return;
}

template <class T, int I>
void DLList<T, I>::remove_all()
{
    while (first_element != nullptr)
    {
        remove(first_element);
    }
}

template <class T, int I>
inline T* DLList<T, I>::link_element(T* new_element)
// Inserts a new element into the linked list.
// Insertion takes place at the back of the list for memory-traversal speed considerations.
{
    num_elements++;
    new_element->previous_element = last_element;
    new_element->next_element = nullptr;
    if (last_element != nullptr)
    {
        last_element->next_element = new_element;
    }
    else // if list was empty
    {
        first_element = new_element;
    }
    last_element = new_element;
    return new_element;
}

template <class T, int I>
inline void DLList<T, I>::unlink_element(T* element)
// Removes an element from the linked list.
{
    num_elements--;
    if (element == first_element)
    {
        first_element = element->next_element;
    }
    if (element == last_element)
    {
        last_element = element->previous_element;
    }
    if (element->next_element != nullptr)
    {
        element->next_element->previous_element = element->previous_element;
    }
    if (element->previous_element != nullptr)
    {
        element->previous_element->next_element = element->next_element;
    }
    return;
}

template <class T, int I>
inline void DLList<T, I>::remove(T* element)
// Removes a single element. No checking is performed on the pointer.
{
    unlink_element(element);
    element->~T();
    MemPool::free(element);
    return;
}

/// The following functions create a new element from the heap and insert it into the linked list.
// These differ only in the number of arguments that is passed to the constructor.
template <class T, int I>
inline T* DLList<T, I>::create()
{
    T* new_element = new (MemPool::malloc()) T();
    return link_element(new_element);
}

template <class T, int I>
template <class Q>
inline T* DLList<T, I>::create(Q par1)
{
    T* new_element = new (MemPool::malloc()) T(par1);
    return link_element(new_element);
}

template <class T, int I>
template <class Q, class R>
inline T* DLList<T, I>::create(Q par1, R par2)
{
    T* new_element = new (MemPool::malloc()) T(par1, par2);
    return link_element(new_element);
}

template <class T, int I>
template <class Q, class R, class S>
inline T* DLList<T, I>::create(Q par1, R par2, S par3)
{
    T* new_element = new (MemPool::malloc()) T(par1, par2, par3);
    return link_element(new_element);
}

template <class T, int I>
// This functions transfers 'element' from 'oldList' to this list.
inline void DLList<T, I>::import(DLList<T, I>& old_list, T* element)
{
    old_list.unlink_element(element);
    link_element(element);
    return;
}

template <class T, int I>
inline void DLList<T, I>::import_set(DLList<T, I>& old_list, T* first_element, T* last_element)
// This functions transfers a number of elements from 'oldList' to this list.
// WARNING: not efficient at all!
{
    T* current = first_element;
    T* temp;
    while (current != nullptr)
    {
        temp = current;
        current = current->next();
        import(old_list, temp);
        if (temp == last_element)
        {
            break;
        }
    }
    return;
}

template <class T>
// this list item should be used as a base class [type 1 - see above]
class DLBaseItem
{
  public:

    template <class X, int I>
    friend class DLList;

  private:

    T* next_element;
    T* previous_element;

  protected:

    // make sure that this cannot be deleted...
    virtual ~DLBaseItem() {};

  public:

    inline T* next() { return next_element; }

    inline T* previous() { return previous_element; }
};

template <class T>
// This is a stand-alone version of the list item. It contains a data object of type T
// and functions to convert between the pointers to the data and pointers to the element
// itself
class DLContainerItem
{
    friend class DLList<DLContainerItem<T>>;

  private:

    DLContainerItem<T>* next_element;
    DLContainerItem<T>* previous_element;

  protected:

    // make sure that items can only be deleted by DLList<DLContainerItem<T> > objects
    virtual ~DLContainerItem() {};

  public:

    T data;

    inline DLContainerItem<T>* next() { return next_element; }

    inline DLContainerItem<T>* previous() { return previous_element; }

    inline T* data_ptr() { return &data; }

    // very ugly hack, but it works [tested with G++ & icc]. For a data object with an unknown location in a known list,
    // call list->first()->containerPtr(data*); for some reason, I need to convert to void* and char*... This should
    // have been done in a better way...
    inline DLContainerItem<T>* container_ptr(T* d_ptr)
    {
        return static_cast<DLContainerItem<T>*>(static_cast<void*>(
        static_cast<short*>(static_cast<void*>(d_ptr))
        - (static_cast<short*>(static_cast<void*>(&data)) - static_cast<short*>(static_cast<void*>(this)))));
    }

    DLContainerItem() {}

    template <class Q>
    inline DLContainerItem(Q par1):
        data(par1)
    {
    }

    template <class Q, class R>
    inline DLContainerItem(Q par1, R par2):
        data(par1, par2)
    {
    }

    template <class Q, class R, class S>
    inline DLContainerItem(Q par1, R par2, S par3):
        data(par1, par2, par3)
    {
    }
};

#endif // INCLUDE_DLLIST_OLD_IMPL_HPP
