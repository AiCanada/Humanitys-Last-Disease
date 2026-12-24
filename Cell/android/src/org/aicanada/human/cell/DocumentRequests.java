package org.aicanada.human.cell;

/** One main-thread file choice at a time. Android can deliver an old result
 * after navigation, renderer loss or recreation of the activity. */
final class DocumentRequests<T> {
    private static final int FIRST = 501;
    private static final int LAST = 0xffff;
    private int last = FIRST - 1;
    private T callback;
    private boolean multiple;

    int lastId() { return last; }

    void restore(int id) {
        if (id >= FIRST && id <= LAST && callback == null) last = id;
    }

    boolean pending() { return callback != null; }

    int begin(T receiver, boolean many) {
        if (receiver == null || pending()) throw new IllegalStateException("Document picker already open");
        last = last == LAST ? FIRST : last + 1;
        callback = receiver;
        multiple = many;
        return last;
    }

    boolean matches(int id) { return pending() && last == id; }
    boolean accepts(int id, int count) { return matches(id) && count > 0 && (multiple || count == 1); }

    T take(int id) {
        if (!matches(id)) return null;
        T receiver = callback;
        callback = null;
        multiple = false;
        return receiver;
    }

    T cancel() { return take(last); }
}
