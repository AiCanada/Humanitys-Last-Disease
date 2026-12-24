package org.aicanada.human.cell;

import java.io.IOException;

/** The page sends a single start, acknowledged chunks, then done. Keep
 * at most one message in the I/O queue. A cancelled transfer stays closed. */
final class DownloadProgress {
    static final int CHUNK_BYTES = 49152;
    private volatile boolean closed;
    private boolean waiting;
    private long remaining = -1;

    // Main thread owns message admission and acknowledgements.
    boolean receive(String data) {
        if (closed || waiting || data == null || data.length() > 66000) return false;
        waiting = true;
        return true;
    }

    boolean acknowledge() {
        if (closed || !waiting) return false;
        waiting = false;
        return true;
    }

    boolean closed() { return closed; }
    void close() { closed = true; }

    // Only the single I/O worker mutates the byte count.
    void start(long size) throws IOException {
        if (closed || size < 0 || remaining != -1) throw new IOException("Invalid download start");
        remaining = size;
    }

    void chunk(int length) throws IOException {
        if (closed || length <= 0 || length > CHUNK_BYTES || length > remaining) {
            throw new IOException("Unexpected download length");
        }
        remaining -= length;
    }

    void checkComplete() throws IOException {
        if (closed || remaining != 0) throw new IOException("Incomplete download");
    }
}
