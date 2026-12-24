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
import java.net.Proxy;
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
    private final PhoneRecorder recorder;
    private final String folder;
    private BlobTransfer activeBlob;
    private WebMessagePort requests;
    private int pageVersion;
    private volatile boolean closed;

    CellDownloads(MainActivity activity, Uri origin) {
        this.activity = activity;
        this.origin = origin;
        this.folder = "H.U.M.A.N/" + ("org.aicanada.human".equals(activity.getPackageName())
                ? "Standalone" : "Mirror");
        this.recorder = new PhoneRecorder(activity, origin);
        script = readScript(activity, "downloads.js");
    }

    static String readScript(MainActivity activity, String name) {
        try (InputStream input = activity.getAssets().open(name)) {
            ByteArrayOutputStream bytes = new ByteArrayOutputStream();
            byte[] buffer = new byte[4096];
            for (int count; (count = input.read(buffer)) != -1;) bytes.write(buffer, 0, count);
            return new String(bytes.toByteArray(), StandardCharsets.UTF_8);
        } catch (IOException error) {
            throw new IllegalStateException("Missing app asset " + name, error);
        }
    }

    private static void closePort(WebMessagePort port) {
        if (port == null) return;
        try { port.close(); }
        catch (RuntimeException ignored) { /* The renderer may have gone away. */ }
    }

    void pageChanged() {
        pageVersion++;
        closePort(requests);
        requests = null;
        if (activeBlob != null) activeBlob.close(false);
        recorder.disconnect();
    }

    void installBlobSupport(WebView view) {
        // A download attribute on a blob anchor does not reliably reach
        // WebView's HTTP DownloadListener. Give only this main-frame origin
        // a port for requesting transfers. No Java object is exposed to frames.
        int version = ++pageVersion;
        view.evaluateJavascript(script, ignored -> {
            if (closed || version != pageVersion || !activity.trustedPage(view)) return;
            closePort(requests);
            WebMessagePort[] ports = view.createWebMessageChannel();
            requests = ports[0];
            requests.setWebMessageCallback(new WebMessagePort.WebMessageCallback() {
                @Override
                public void onMessage(WebMessagePort port, WebMessage message) {
                    String url = message.getData();
                    if (port != requests || closed || version != pageVersion || url == null || url.length() > 2048
                            || !url.startsWith("blob:" + origin + "/")) return;
                    download(view, url, null, null, null);
                }
            });
            view.postWebMessage(new WebMessage("human-cell-download-port",
                    new WebMessagePort[]{ports[1]}), origin);
            recorder.connect(view);
        });
    }

    void download(WebView view, String url, String agent, String disposition, String mime) {
        if (closed || !activity.trustedPage(view) || url == null) return;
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
        if (!"http".equals(address.getScheme()) || !DesktopAddress.sameOrigin(origin.toString(), url)) {
            activity.toast("This download is outside the H.U.M.A.N connection.");
            return;
        }
        String cookie = cookieForOrigin(CookieManager.getInstance().getCookie(url));
        io.execute(() -> downloadHttp(url, agent, cookie, name, mime));
    }

    private String cookieForOrigin(String cookies) {
        if (cookies == null) return null;
        String name;
        if (DesktopAddress.EMBEDDED.equals(origin.toString())) name = "HumanPhone=";
        else if (origin.getPort() == 4177 || origin.getPort() == 4182) name = "HumanMirror" + origin.getPort() + "=";
        else return null;
        for (String item : cookies.split(";")) {
            String value = item.trim();
            if (value.startsWith(name) && value.substring(name.length()).matches("[a-f0-9]{64}")) return value;
        }
        return null;
    }

    private void downloadHttp(String url, String agent, String cookie, String name, String mime) {
        HttpURLConnection connection = null;
        SavedFile file = null;
        try {
            if (closed) return;
            if (!CellNetwork.available(activity, origin)) throw new IOException("Desktop VPN disconnected");
            connection = (HttpURLConnection) new URL(url).openConnection(Proxy.NO_PROXY);
            connection.setUseCaches(false);
            connection.setInstanceFollowRedirects(false);
            connection.setConnectTimeout(15_000);
            connection.setReadTimeout(60_000);
            connection.setRequestProperty("Accept-Encoding", "identity");
            if (agent != null) connection.setRequestProperty("User-Agent", agent);
            if (cookie != null) connection.setRequestProperty("Cookie", cookie);
            int status = connection.getResponseCode();
            if (status != 200) throw new IOException("Download returned HTTP " + status);
            file = new SavedFile(name, mime == null ? connection.getContentType() : mime);
            try (InputStream input = connection.getInputStream()) {
                byte[] buffer = new byte[65536];
                for (int count; (count = input.read(buffer)) != -1;) file.write(buffer, count);
            }
            long expected = connection.getContentLengthLong();
            if (expected >= 0 && file.written != expected) throw new IOException("Incomplete download");
            file.finish(null);
            activity.toast("Saved in Downloads/" + folder + "/" + file.name);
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
        private final DownloadProgress progress = new DownloadProgress();
        private SavedFile file;

        BlobTransfer(WebMessagePort port) { this.port = port; }

        void armTimeout() {
            main.removeCallbacks(timeout);
            main.postDelayed(timeout, BLOB_TIMEOUT_MS);
        }

        void receive(String data) {
            if (!progress.receive(data)) {
                close(false);
                return;
            }
            armTimeout();
            io.execute(() -> {
                if (progress.closed()) return;
                try {
                    JSONObject message = new JSONObject(data);
                    switch (message.getString("type")) {
                        case "start":
                            Object size = message.get("size");
                            if (!(size instanceof Integer || size instanceof Long)) throw new IOException("Invalid size");
                            progress.start(((Number) size).longValue());
                            file = new SavedFile(message.getString("name"), message.getString("mime"));
                            break;
                        case "chunk":
                            if (file == null) throw new IOException("Missing download start");
                            String encoded = message.getString("data");
                            if (encoded.length() > 65536) throw new IOException("Oversized download chunk");
                            byte[] bytes = Base64.decode(encoded, Base64.DEFAULT);
                            progress.chunk(bytes.length);
                            file.write(bytes, bytes.length);
                            break;
                        case "done":
                            progress.checkComplete();
                            file.finish(progress);
                            main.post(() -> close(true));
                            return;
                        default:
                            throw new IOException("Download unavailable");
                    }
                    main.post(() -> {
                        if (!progress.acknowledge()) return;
                        armTimeout();
                        try { port.postMessage(new WebMessage("next")); }
                        catch (RuntimeException error) { close(false); }
                    });
                } catch (Exception error) {
                    main.post(() -> close(false));
                }
            });
        }

        void close(boolean success) {
            if (progress.closed()) return;
            progress.close();
            main.removeCallbacks(timeout);
            closePort(port);
            activeBlob = null;
            if (success) activity.toast("Saved in Downloads/" + folder + "/" + file.name);
            else {
                io.execute(() -> { if (file != null) file.abort(); });
                if (!closed) activity.toast("Could not save the download. Try again.");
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
            name = filename.replaceAll("[\\p{Cc}\\p{Cf}/\\\\:*?\"<>|]", "_").trim();
            if (name.isEmpty() || name.startsWith(".") || name.endsWith(".")
                    || name.getBytes(StandardCharsets.UTF_8).length > 220) {
                throw new IOException("Invalid filename");
            }
            if (mime == null || !mime.matches("[a-zA-Z0-9.+_-]{1,80}/[a-zA-Z0-9.+_-]{1,120}")) {
                mime = "application/octet-stream";
            }
            ContentValues values = new ContentValues();
            values.put(MediaStore.Downloads.DISPLAY_NAME, name);
            values.put(MediaStore.Downloads.MIME_TYPE, mime);
            values.put(MediaStore.Downloads.RELATIVE_PATH, Environment.DIRECTORY_DOWNLOADS + "/" + folder);
            values.put(MediaStore.Downloads.IS_PENDING, 1);
            item = activity.getContentResolver().insert(MediaStore.Downloads.EXTERNAL_CONTENT_URI, values);
            if (item == null) throw new IOException("Could not create the download");
            try {
                output = activity.getContentResolver().openOutputStream(item);
                if (output == null) throw new IOException("Could not open the download");
            } catch (IOException | RuntimeException error) {
                deletePending();
                throw error;
            }
        }

        void write(byte[] data, int count) throws IOException {
            if (closed) throw new IOException("Download cancelled");
            output.write(data, 0, count);
            written += count;
        }

        void finish(DownloadProgress progress) throws IOException {
            if (closed) throw new IOException("Download cancelled");
            output.close();
            // The page or activity can close while storage is flushing.
            if (closed) throw new IOException("Download cancelled");
            if (progress != null) progress.checkComplete();
            ContentValues values = new ContentValues();
            values.put(MediaStore.Downloads.IS_PENDING, 0);
            if (activity.getContentResolver().update(item, values, null, null) != 1) {
                throw new IOException("Could not publish the download");
            }
            published = true;
        }

        private void deletePending() {
            try { activity.getContentResolver().delete(item, null, null); }
            catch (RuntimeException ignored) {
                // If storage disappeared, leave the row pending for MediaStore cleanup.
            }
        }

        void abort() {
            if (published) return;
            try { output.close(); } catch (IOException | RuntimeException ignored) { }
            deletePending();
        }
    }

    void close() {
        closed = true;
        pageChanged();
        io.shutdown();
    }
}
