package org.aicanada.human.cell;

import android.content.res.AssetManager;
import android.webkit.WebResourceRequest;
import android.webkit.WebResourceResponse;

import org.json.JSONArray;
import org.json.JSONException;
import org.json.JSONObject;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.Iterator;
import java.util.Map;

/** Serve the installed interface at the selected API origin without a file URL or JS bridge. */
final class PhoneWorkspace {
    static final String LOCAL = "https://appassets.androidplatform.net";
    private static final class Asset {
        final String mime;
        final byte[] bytes;

        Asset(String mime, InputStream stream) throws IOException {
            this.mime = mime;
            ByteArrayOutputStream output = new ByteArrayOutputStream();
            byte[] chunk = new byte[16384];
            for (int n; (n = stream.read(chunk)) != -1;) output.write(chunk, 0, n);
            bytes = output.toByteArray();
        }
    }

    private final Map<String, Asset> routes = new HashMap<>();
    private final Map<String, String> headers = new HashMap<>();

    PhoneWorkspace(AssetManager assets) {
        // Read the complete, small bundle before WebView installs its own resource
        // paths. Its request threads only need immutable bytes from this point.
        try (InputStream in = assets.open("routes.json");
             java.util.Scanner scanner = new java.util.Scanner(in, "UTF-8").useDelimiter("\\A")) {
            JSONObject index = new JSONObject(scanner.next());
            for (Iterator<String> keys = index.keys(); keys.hasNext();) {
                String route = keys.next();
                JSONArray entry = index.getJSONArray(route);
                try (InputStream stream = assets.open(entry.getString(0))) {
                    routes.put(route, new Asset(entry.getString(1), stream));
                }
            }
        } catch (IOException | JSONException error) {
            throw new IllegalStateException("Missing installed interface", error);
        }
        headers.put("Cache-Control", "no-store");
        headers.put("X-Content-Type-Options", "nosniff");
        headers.put("Referrer-Policy", "no-referrer");
        headers.put("Permissions-Policy", "camera=(), microphone=(), geolocation=(), payment=()");
        headers.put("Cross-Origin-Resource-Policy", "same-origin");
        headers.put("X-Frame-Options", "DENY");
        // 3Dmol creates its surface worker from a local Blob. Keep the main
        // document's scripts restricted to the packaged origin.
        headers.put("Content-Security-Policy", "default-src 'none'; script-src 'self'; worker-src 'self' blob:; "
                + "style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; font-src 'self'; "
                + "connect-src 'self'; media-src blob:; base-uri 'none'; form-action 'none'; "
                + "frame-ancestors 'none'; frame-src 'self'");
    }

    WebResourceResponse serve(WebResourceRequest request, boolean local) {
        String path = request.getUrl().getEncodedPath();
        Asset entry = routes.get(path);
        if (entry != null && "GET".equals(request.getMethod())) {
            return new WebResourceResponse(entry.mime, "UTF-8", 200, "OK", headers,
                    new ByteArrayInputStream(entry.bytes));
        }
        if (path != null && (path.startsWith("/api/") || path.startsWith("/workflow/"))) {
            if (local) return failure(503, "Choose API to connect to your desktop.");
            return null; // Let WebView preserve POST bodies and the selected same-origin credentials.
        }
        return failure(404, "Unknown resource");
    }

    private WebResourceResponse failure(int code, String message) {
        byte[] json = ("{\"error\":" + JSONObject.quote(message) + "}").getBytes(StandardCharsets.UTF_8);
        return new WebResourceResponse("application/json", "UTF-8", code, "Unavailable", headers,
                new ByteArrayInputStream(json));
    }
}
