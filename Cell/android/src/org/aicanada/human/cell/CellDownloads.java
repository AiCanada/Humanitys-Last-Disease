package org.aicanada.human.cell;

import android.content.ContentValues;
import android.net.Uri;
import android.os.Environment;
import android.os.Handler;
import android.os.Looper;
import android.provider.MediaStore;
import android.util.Base64;
import android.webkit.CookieManager;
import android.webkit.URLUtil;
import android.webkit.WebMessage;
import android.webkit.WebMessagePort;
import android.webkit.WebView;

import org.json.JSONObject;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.net.HttpURLConnection;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;

/** Save requested reports and other exports with Android's scoped storage. */
final class CellDownloads {
    private static final long BLOB_TIMEOUT_MS = 60_000;
    private final MainActivity activity;
    private final Uri origin;
    private final Handler main = new Handler(Looper.getMainLooper());
    private final ExecutorService io = Executors.newSingleThreadExecutor();
    private final String script;
    private BlobTransfer activeBlob;

    CellDownloads(MainActivity activity, Uri origin) {
        this.activity = activity;
        this.origin = origin;
        try (InputStream input = activity.getAssets().open("downloads.js")) {
            ByteArrayOutputStream bytes = new ByteArrayOutputStream();
            byte[] buffer = new byte[4096];
            for (int count; (count = input.read(buffer)) != -1;) bytes.write(buffer, 0, count);
            script = new String(bytes.toByteArray(), StandardCharsets.UTF_8);
        } catch (IOException error) {
            throw new IllegalStateException("Missing download support", error);
        }
    }

    void installBlobSupport(WebView view) {
        view.evaluateJavascript(script, null);
    }

    void download(WebView view, String url, String agent, String disposition, String mime) {
        String name = URLUtil.guessFileName(url, disposition, mime);
        if (url.startsWith("blob:" + origin + "/")) {
            if (activeBlob != null) {
                activity.toast("A file is already being saved. Try again when it finishes.");
                return;
            }
            beginBlob(view, url, name, mime);
            return;
        }
        Uri address = Uri.parse(url);
        if (!"http".equals(address.getScheme()) || !origin.getHost().equals(address.getHost())
                || origin.getPort() != address.getPort() || address.getUserInfo() != null) {
            activity.toast("This download is outside the H.U.M.A.N connection.");
            return;
        }
        String cookie = CookieManager.getInstance().getCookie(url);
        io.execute(() -> downloadHttp(url, agent, cookie, name, mime));
    }

    private void downloadHttp(String url, String agent, String cookie, String name, String mime) {
        HttpURLConnection connection = null;
        SavedFile file = null;
        try {
            connection = (HttpURLConnection) new URL(url).openConnection();
            connection.setInstanceFollowRedirects(false);
            connection.setConnectTimeout(15_000);
            connection.setReadTimeout(60_000);
            connection.setRequestProperty("Accept-Encoding", "identity");
            if (agent != null) connection.setRequestProperty("User-Agent", agent);
            if (cookie != null) connection.setRequestProperty("Cookie", cookie);
            int status = connection.getResponseCode();
            if (status < 200 || status >= 300) throw new IOException("Download returned HTTP " + status);
            file = new SavedFile(name, mime == null ? connection.getContentType() : mime);
            try (InputStream input = connection.getInputStream()) {
                byte[] buffer = new byte[65536];
                for (int count; (count = input.read(buffer)) != -1;) file.write(buffer, count);
            }
            long expected = connection.getContentLengthLong();
            if (expected >= 0 && file.written != expected) throw new IOException("Incomplete download");
            file.finish();
            activity.toast("Saved in Downloads/H.U.M.A.N: " + file.name);
        } catch (IOException | RuntimeException error) {
            if (file != null) file.abort();
            activity.toast("Could not save the download. Try again.");
        } finally {
            if (connection != null) connection.disconnect();
        }
    }

    private void beginBlob(WebView view, String url, String name, String mime) {
        try {
            JSONObject request = new JSONObject();
            request.put("type", "human-cell-download");
            request.put("url", url);
            request.put("name", name);
            request.put("mime", mime == null ? "application/octet-stream" : mime);
            WebMessagePort[] channel = view.createWebMessageChannel();
            BlobTransfer transfer = new BlobTransfer(channel[0]);
            activeBlob = transfer;
            transfer.armTimeout();
            channel[0].setWebMessageCallback(new WebMessagePort.WebMessageCallback() {
                @Override
                public void onMessage(WebMessagePort port, WebMessage message) {
                    transfer.receive(message.getData());
                }
            });
            view.postWebMessage(new WebMessage(request.toString(), new WebMessagePort[]{channel[1]}), origin);
        } catch (Exception error) {
            if (activeBlob != null) activeBlob.close(false);
            else activity.toast("Could not start the download.");
        }
    }

    private final class BlobTransfer {
        private final WebMessagePort port;
        private final Runnable timeout = () -> close(false);
        private volatile boolean closed;
        private SavedFile file;
        private long expected;

        BlobTransfer(WebMessagePort port) { this.port = port; }

        void armTimeout() {
            main.removeCallbacks(timeout);
            main.postDelayed(timeout, BLOB_TIMEOUT_MS);
        }

        void receive(String data) {
            if (closed) return;
            armTimeout();
            io.execute(() -> {
                if (closed) return;
                try {
                    JSONObject message = new JSONObject(data);
                    switch (message.getString("type")) {
                        case "start":
                            if (file != null) throw new IOException("Duplicate download start");
                            expected = message.getLong("size");
                            if (expected < 0) throw new IOException("Invalid download size");
                            file = new SavedFile(message.getString("name"), message.getString("mime"));
                            break;
                        case "chunk":
                            if (file == null) throw new IOException("Missing download start");
                            String encoded = message.getString("data");
                            if (encoded.length() > 65536) throw new IOException("Oversized download chunk");
                            byte[] bytes = Base64.decode(encoded, Base64.DEFAULT);
                            if (bytes.length == 0 || file.written + bytes.length > expected) {
                                throw new IOException("Unexpected download length");
                            }
                            file.write(bytes, bytes.length);
                            break;
                        case "done":
                            if (file == null || file.written != expected) throw new IOException("Incomplete download");
                            file.finish();
                            main.post(() -> close(true));
                            return;
                        default:
                            throw new IOException("Download unavailable");
                    }
                    main.post(() -> {
                        if (closed) return;
                        try { port.postMessage(new WebMessage("next")); }
                        catch (RuntimeException error) { close(false); }
                    });
                } catch (Exception error) {
                    main.post(() -> close(false));
                }
            });
        }

        void close(boolean success) {
            if (closed) return;
            closed = true;
            main.removeCallbacks(timeout);
            port.close();
            activeBlob = null;
            if (success) activity.toast("Saved in Downloads/H.U.M.A.N: " + file.name);
            else {
                io.execute(() -> { if (file != null) file.abort(); });
                activity.toast("Could not save the download. Try again.");
            }
        }
    }

    private final class SavedFile {
        private final Uri item;
        private final OutputStream output;
        private final String name;
        private long written;
        private boolean published;

        SavedFile(String filename, String mime) throws IOException {
            name = filename.replaceAll("[\\p{Cntrl}/\\\\:*?\"<>|]", "_").trim();
            if (name.isEmpty() || name.equals(".") || name.equals("..") || name.length() > 180) {
                throw new IOException("Invalid filename");
            }
            ContentValues values = new ContentValues();
            values.put(MediaStore.Downloads.DISPLAY_NAME, name);
            values.put(MediaStore.Downloads.MIME_TYPE, mime == null || mime.isEmpty() ? "application/octet-stream" : mime);
            values.put(MediaStore.Downloads.RELATIVE_PATH, Environment.DIRECTORY_DOWNLOADS + "/H.U.M.A.N");
            values.put(MediaStore.Downloads.IS_PENDING, 1);
            item = activity.getContentResolver().insert(MediaStore.Downloads.EXTERNAL_CONTENT_URI, values);
            if (item == null) throw new IOException("Could not create the download");
            try {
                output = activity.getContentResolver().openOutputStream(item);
                if (output == null) throw new IOException("Could not open the download");
            } catch (IOException | RuntimeException error) {
                activity.getContentResolver().delete(item, null, null);
                throw error;
            }
        }

        void write(byte[] data, int count) throws IOException {
            output.write(data, 0, count);
            written += count;
        }

        void finish() throws IOException {
            output.close();
            ContentValues values = new ContentValues();
            values.put(MediaStore.Downloads.IS_PENDING, 0);
            if (activity.getContentResolver().update(item, values, null, null) != 1) {
                throw new IOException("Could not publish the download");
            }
            published = true;
        }

        void abort() {
            if (published) return;
            try { output.close(); } catch (IOException ignored) { }
            activity.getContentResolver().delete(item, null, null);
        }
    }

    void close() {
        if (activeBlob != null) activeBlob.close(false);
        io.shutdown();
    }
}
