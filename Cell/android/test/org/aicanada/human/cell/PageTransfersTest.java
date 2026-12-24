package org.aicanada.human.cell;

import java.io.IOException;

/** Runs on the JDK without an emulator or access to real documents. */
final class PageTransfersTest {
    private interface Action { void run() throws IOException; }

    private static void check(boolean condition) {
        if (!condition) throw new AssertionError("Unexpected transfer state");
    }

    private static void rejected(Action action) throws IOException {
        try { action.run(); }
        catch (IOException expected) { return; }
        throw new AssertionError("Accepted an invalid transfer");
    }

    private static void documentChoices() {
        DocumentRequests<String> requests = new DocumentRequests<>();
        int first = requests.begin("first", false);
        check(requests.accepts(first, 1) && !requests.accepts(first, 2));
        check(!requests.accepts(first, 0) && requests.pending());
        check("first".equals(requests.cancel()));
        check(requests.cancel() == null && !requests.pending());
        int second = requests.begin("second", true);
        check(!requests.accepts(first, 1) && requests.take(first) == null);
        check(requests.accepts(second, 3) && requests.accepts(second, 1));
        check("second".equals(requests.take(second)) && requests.take(second) == null);

        int obsolete = requests.begin("old page", false);
        DocumentRequests<String> recreated = new DocumentRequests<>();
        recreated.restore(requests.lastId());
        int current = recreated.begin("new page", false);
        check(current != obsolete && recreated.take(obsolete) == null);
        check("new page".equals(recreated.take(current)));
        recreated.restore(65535);
        int wrapped = recreated.begin("wrapped", true);
        check(wrapped > 0 && wrapped < 65535 && recreated.take(65535) == null);
        check("wrapped".equals(recreated.take(wrapped)));
    }

    private static void download() throws IOException {
        DownloadProgress transfer = new DownloadProgress();
        check(!transfer.receive(null) && !transfer.receive(new String(new char[66001])));
        check(!transfer.acknowledge() && transfer.receive("start"));
        check(!transfer.receive("extra"));
        rejected(() -> transfer.start(-1));
        rejected(() -> transfer.chunk(5));
        rejected(transfer::checkComplete);
        int limit = DownloadProgress.CHUNK_BYTES;
        transfer.start(limit + 11);
        check(transfer.acknowledge() && !transfer.acknowledge());
        rejected(() -> transfer.start(1));
        check(transfer.receive("chunk"));
        rejected(() -> transfer.chunk(0));
        rejected(() -> transfer.chunk(limit + 1));
        transfer.chunk(limit);
        check(transfer.acknowledge());
        rejected(transfer::checkComplete);
        check(transfer.receive("chunk"));
        rejected(() -> transfer.chunk(12));
        transfer.chunk(11);
        check(transfer.acknowledge() && transfer.receive("done"));
        transfer.checkComplete();
        transfer.close();
        check(transfer.closed() && !transfer.acknowledge() && !transfer.receive("chunk"));
        rejected(transfer::checkComplete);

        DownloadProgress empty = new DownloadProgress();
        empty.start(0);
        empty.checkComplete();
        rejected(() -> empty.chunk(1));

        DownloadProgress interrupted = new DownloadProgress();
        interrupted.start(Long.MAX_VALUE);
        interrupted.chunk(limit);
        interrupted.close();
        rejected(() -> interrupted.chunk(1));
        rejected(interrupted::checkComplete);
    }

    public static void main(String[] args) throws IOException {
        documentChoices();
        download();
        System.out.println("Stale file choices, recreation, bounded chunks, cancellation and exact lengths passed");
    }
}
