package org.aicanada.human.cell;

import android.app.Activity;
import android.app.AlertDialog;
import android.content.ActivityNotFoundException;
import android.content.Intent;
import android.content.pm.PackageManager;
import android.content.res.Configuration;
import android.graphics.Bitmap;
import android.graphics.Color;
import android.net.Uri;
import android.os.Build;
import android.os.Bundle;
import android.text.InputType;
import android.util.Log;
import android.view.Gravity;
import android.view.View;
import android.view.WindowInsets;
import android.view.WindowInsetsController;
import android.webkit.CookieManager;
import android.webkit.RenderProcessGoneDetail;
import android.webkit.ValueCallback;
import android.webkit.WebChromeClient;
import android.webkit.WebResourceError;
import android.webkit.WebResourceRequest;
import android.webkit.WebResourceResponse;
import android.webkit.WebSettings;
import android.webkit.WebView;
import android.webkit.WebViewClient;
import android.widget.Button;
import android.widget.EditText;
import android.widget.FrameLayout;
import android.widget.LinearLayout;
import android.widget.TextView;
import android.widget.Toast;
import android.window.OnBackInvokedCallback;
import android.window.OnBackInvokedDispatcher;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.net.HttpURLConnection;
import java.net.Proxy;
import java.net.URL;
import java.util.Collections;

/** Independent phone workspace or shared desktop, each in its own installed app. */
public final class MainActivity extends Activity {
    private static final String LAST_FILE_REQUEST = "last_file_request";
    private static final int BACKGROUND = Color.rgb(12, 24, 39);
    private static final String CONNECTION = "desktop_connection";
    private static final String LOG_TAG = "HumanCell";
    private static final int MIRROR_WAIT_MS = 10000;

    private volatile Uri origin;
    private PhoneWorkspace workspace;
    private FrameLayout root;
    private CameraHeader cameraHeader;
    private volatile WebView webView;
    private LinearLayout status;
    private TextView statusText;
    private Button retry;
    private Button changeDesktop;
    private final DocumentRequests<ValueCallback<Uri[]>> documents = new DocumentRequests<>();
    private CellDownloads downloads;
    private View customView;
    private WebChromeClient.CustomViewCallback customViewCallback;
    private Runnable unregisterBack;
    private boolean loadFailed;
    private boolean onDevice;
    private boolean embedded;
    private int connectionAttempt;
    private final Runnable slowMirror = () -> {
        if (!isFinishing() && !isDestroyed() && workspace == null && !loadFailed
                && status.getVisibility() == View.VISIBLE) {
            // Keep the current connection alive. Never resubmit a request
            // or replace the user's saved address on a slow network.
            showStatus("Still waiting for the shared desktop. Check that Mirror is running on your computer.", true);
        }
    };

    @Override
    protected void onCreate(Bundle state) {
        super.onCreate(state);
        if (state != null) documents.restore(state.getInt(LAST_FILE_REQUEST));
        root = new FrameLayout(this);
        root.setBackgroundColor(BACKGROUND);
        if (Build.VERSION.SDK_INT >= 30) {
            // Android 15 enforces edge-to-edge for this app's target SDK.
            if (Build.VERSION.SDK_INT < 35) enableEdgeToEdgeBeforeAndroid15();
            cameraHeader = new CameraHeader(root);
        }
        setContentView(root);
        if ("org.aicanada.human".equals(getPackageName())) workspace = new PhoneWorkspace(getAssets());
        embedded = workspace != null && DesktopAddress.EMBEDDED.equals(getString(R.string.cell_origin));
        onDevice = embedded || (workspace != null && DesktopAddress.PHONE_CPU.equals(getString(R.string.cell_origin)));
        makeStatus();
        if (embedded) {
            startEngine();
            return;
        }
        if (onDevice) {
            // A previous desktop-linked app may have saved a remote address.
            // Keep that preference for portable builds and ignore it here.
            useDesktop(DesktopAddress.PHONE_CPU);
            return;
        }
        String saved = getPreferences(MODE_PRIVATE).getString(CONNECTION, getString(R.string.cell_origin));
        String address = DesktopAddress.parse(saved, workspace != null);
        if (workspace != null && PhoneWorkspace.LOCAL.equals(saved)) address = PhoneWorkspace.LOCAL;
        if (address == null) {
            if (workspace != null) useDesktop(PhoneWorkspace.LOCAL);
            else showStatus("Connect to your H.U.M.A.N desktop over Tailscale.", false);
            chooseDesktop();
        } else {
            useDesktop(address);
        }
    }

    // On Android 11–14 the platform still needs an explicit edge-to-edge opt-in.
    @SuppressWarnings("deprecation")
    private void enableEdgeToEdgeBeforeAndroid15() {
        getWindow().setDecorFitsSystemWindows(false);
    }

    private void makeWebView() {
        webView = new WebView(this);
        webView.setBackgroundColor(BACKGROUND);
        WebSettings settings = webView.getSettings();
        settings.setJavaScriptEnabled(true);
        settings.setDomStorageEnabled(true);
        settings.setAllowFileAccess(false);
        // Files enter through a user-granted document selection, never direct
        // content:// or file:// page navigation.
        settings.setAllowContentAccess(false);
        settings.setGeolocationEnabled(false);
        settings.setSafeBrowsingEnabled(true);
        CookieManager.getInstance().setAcceptThirdPartyCookies(webView, false);
        settings.setMixedContentMode(WebSettings.MIXED_CONTENT_NEVER_ALLOW);
        settings.setJavaScriptCanOpenWindowsAutomatically(false);
        webView.setWebViewClient(new CellWebViewClient());
        webView.setWebChromeClient(new CellChromeClient());
        WebView current = webView;
        webView.setDownloadListener((url, agent, disposition, mime, length) -> {
            if (current == webView && trustedPage(current)) {
                downloads.download(current, url, agent, disposition, mime);
            }
        });
        root.addView(webView, 0, new FrameLayout.LayoutParams(-1, -1));
    }

    private void makeStatus() {
        status = new LinearLayout(this);
        status.setOrientation(LinearLayout.VERTICAL);
        // The full-window connection panel owns input until a trusted page
        // is ready. Its individual controls remain accessible.
        status.setClickable(true);
        status.setImportantForAccessibility(View.IMPORTANT_FOR_ACCESSIBILITY_NO);
        status.setGravity(Gravity.CENTER);
        status.setBackgroundColor(BACKGROUND);
        int margin = Math.round(28 * getResources().getDisplayMetrics().density);
        status.setPadding(margin, margin, margin, margin);
        if (workspace == null) {
            TextView label = new TextView(this);
            label.setText("Desktop Mirror");
            label.setTextSize(14);
            label.setTextColor(Color.rgb(175, 220, 255));
            label.setGravity(Gravity.CENTER);
            label.setPadding(0, 0, 0, margin / 2);
            status.addView(label, new LinearLayout.LayoutParams(-1, -2));
        }
        statusText = new TextView(this);
        statusText.setTextColor(Color.WHITE);
        statusText.setTextSize(17);
        statusText.setGravity(Gravity.CENTER);
        if (workspace == null) statusText.setAccessibilityLiveRegion(View.ACCESSIBILITY_LIVE_REGION_POLITE);
        status.addView(statusText, new LinearLayout.LayoutParams(-1, -2));
        retry = new Button(this);
        retry.setText("Retry");
        retry.setOnClickListener(view -> {
            if (embedded) startEngine();
            else connect();
        });
        status.addView(retry, new LinearLayout.LayoutParams(-2, -2));
        changeDesktop = new Button(this);
        changeDesktop.setText(onDevice ? "Phone engine" : workspace == null ? "Change desktop" : "Compute connection");
        changeDesktop.setOnClickListener(view -> chooseDesktop());
        status.addView(changeDesktop, new LinearLayout.LayoutParams(-2, -2));
        root.addView(status, new FrameLayout.LayoutParams(-1, -1));
    }

    private void showStatus(String message, boolean canRetry) {
        if (cameraHeader != null) cameraHeader.pageChanged(null);
        if (webView != null) webView.setImportantForAccessibility(View.IMPORTANT_FOR_ACCESSIBILITY_NO_HIDE_DESCENDANTS);
        statusText.setText(message);
        retry.setVisibility(canRetry ? View.VISIBLE : View.GONE);
        changeDesktop.setVisibility(!embedded && (canRetry || origin == null) ? View.VISIBLE : View.GONE);
        status.setVisibility(View.VISIBLE);
    }

    private void startEngine() {
        try {
            PhoneEngineService.start(this);
            awaitEngine(++connectionAttempt);
        } catch (IllegalStateException | SecurityException failure) {
            showStatus("Open H.U.M.A.N in the foreground to start the phone engine.", true);
        }
    }

    private void awaitEngine(int attempt) {
        if (isFinishing() || isDestroyed() || attempt != connectionAttempt) return;
        String cookie = PhoneEngineService.cookie();
        if (cookie == null) {
            boolean failed = PhoneEngineService.failed();
            showStatus(PhoneEngineService.status(), failed);
            if (!failed) root.postDelayed(() -> awaitEngine(attempt), 450);
            return;
        }
        CookieManager.getInstance().setCookie(DesktopAddress.EMBEDDED + "/",
                cookie + "; Path=/; HttpOnly; SameSite=Strict", accepted -> {
                    if (isFinishing() || isDestroyed() || attempt != connectionAttempt) return;
                    if (accepted && cookie.equals(PhoneEngineService.cookie())) useDesktop(DesktopAddress.EMBEDDED);
                    else showStatus("Could not open the private phone session. Retry to reconnect.", true);
                });
    }

    private void chooseDesktop() {
        if (onDevice) {
            AlertDialog.Builder phone = new AlertDialog.Builder(this)
                    .setTitle("H.U.M.A.N • On this phone")
                    .setMessage("Jobs and files stay on this phone. Use Machines to check the CPU engine. "
                            + "Online features use the providers you configure. Open H.U.M.A.N Mirror for desktop access.")
                    .setPositiveButton("Check engine", (dialog, which) -> connectPhoneCpu())
                    .setNegativeButton("Close", null);
            if (embedded) phone.setNeutralButton("Stop engine", (dialog, which) ->
                    new AlertDialog.Builder(this)
                            .setTitle("Stop the phone engine?")
                            .setMessage("This interrupts any work still running on this phone. Completed files stay saved.")
                            .setPositiveButton("Stop", (confirm, button) -> {
                                stopService(new Intent(this, PhoneEngineService.class));
                                finish();
                            })
                            .setNegativeButton("Keep running", null).show());
            phone.show();
            return;
        }
        EditText address = new EditText(this);
        address.setInputType(InputType.TYPE_CLASS_TEXT | InputType.TYPE_TEXT_VARIATION_URI);
        address.setSingleLine(true);
        address.setHint("100.x.y.z");
        if (origin != null && !PhoneWorkspace.LOCAL.equals(origin.toString())) {
            address.setText(origin.toString());
            address.setSelectAllOnFocus(true);
        }
        FrameLayout field = new FrameLayout(this);
        int padding = Math.round(24 * getResources().getDisplayMetrics().density);
        field.setPadding(padding, 0, padding, 0);
        field.addView(address, new FrameLayout.LayoutParams(-1, -2));
        View connectionFields = field;
        Button phoneCpu = null;
        if (workspace != null) {
            LinearLayout choices = new LinearLayout(this);
            choices.setOrientation(LinearLayout.VERTICAL);
            choices.addView(field, new LinearLayout.LayoutParams(-1, -2));
            phoneCpu = new Button(this);
            phoneCpu.setText("Use this phone (CPU generation)");
            LinearLayout.LayoutParams buttonLayout = new LinearLayout.LayoutParams(-1, -2);
            buttonLayout.setMargins(padding, padding / 2, padding, 0);
            choices.addView(phoneCpu, buttonLayout);
            connectionFields = choices;
        }
        AlertDialog.Builder builder = new AlertDialog.Builder(this)
                .setTitle(workspace == null ? "H.U.M.A.N Mirror" : "H.U.M.A.N • Compute connection")
                .setMessage(workspace == null
                        ? "Enter the desktop Tailscale IPv4 address or the mirror link. Tabs follow the shared window."
                        : "Choose the phone CPU engine or enter the desktop Tailscale address for jobs and saved runs. "
                          + "You can open files and use the viewer on this phone without a connection.")
                .setView(connectionFields)
                .setPositiveButton("Connect", null)
                .setNegativeButton("Cancel", null);
        if (workspace != null && origin != null && !PhoneWorkspace.LOCAL.equals(origin.toString())) {
            builder.setNeutralButton("Viewer only", (dialog, which) -> useDesktop(PhoneWorkspace.LOCAL));
        }
        AlertDialog dialog = builder.create();
        if (phoneCpu != null) {
            phoneCpu.setOnClickListener(view -> {
                dialog.dismiss();
                connectPhoneCpu();
            });
        }
        dialog.setOnShowListener(ignored -> dialog.getButton(AlertDialog.BUTTON_POSITIVE).setOnClickListener(view -> {
            String selected = DesktopAddress.parse(address.getText().toString(), workspace != null);
            if (selected == null) {
                address.setError(workspace == null ? "Enter a Tailscale IPv4 address or a mirror link on 4177 or 4182."
                        : "Enter a Tailscale IPv4 address or the API link on 4180.");
                return;
            }
            dialog.dismiss();
            if (DesktopAddress.PHONE_CPU.equals(selected)) connectPhoneCpu();
            else useDesktop(selected);
        }));
        dialog.show();
    }

    private void connectPhoneCpu() {
        int attempt = ++connectionAttempt;
        new Thread(() -> {
            HttpURLConnection connection = null;
            boolean ready = false;
            try {
                URL endpoint = new URL((embedded ? DesktopAddress.EMBEDDED : DesktopAddress.PHONE_CPU)
                        + "/api/phone-engine");
                connection = (HttpURLConnection) endpoint.openConnection(Proxy.NO_PROXY);
                String cookie = PhoneEngineService.cookie();
                if (embedded && cookie != null) connection.setRequestProperty("Cookie", cookie);
                connection.setConnectTimeout(2500);
                connection.setReadTimeout(2500);
                connection.setInstanceFollowRedirects(false);
                ready = connection.getResponseCode() == 200
                        && connection.getHeaderField("X-Game-UI-Protocol") != null;
            } catch (IOException ignored) {
                // The installed viewer remains available while the engine starts.
            } finally {
                if (connection != null) connection.disconnect();
            }
            boolean available = ready;
            runOnUiThread(() -> {
                if (isFinishing() || isDestroyed() || attempt != connectionAttempt) return;
                if (available && onDevice) toast("The CPU engine is running on this phone.");
                else if (available) useDesktop(DesktopAddress.PHONE_CPU);
                else if (embedded) startEngine();
                else toast("Start the local phone CPU engine, then try again.");
            });
        }, "phone-cpu-connection").start();
    }

    private void useDesktop(String address) {
        if (onDevice && !getString(R.string.cell_origin).equals(address)) {
            throw new IllegalArgumentException("This build only uses the phone engine.");
        }
        connectionAttempt++;
        Uri selected = Uri.parse(address);
        if (!selected.equals(origin)) {
            // Register once. The callback always looks up the current WebView.
            if (origin == null && Build.VERSION.SDK_INT >= 33) {
                unregisterBack = Android13Back.register(this);
            }
            cancelFilePicker();
            if (downloads != null) downloads.close();
            if (webView != null) {
                root.removeView(webView);
                webView.destroy();
                webView = null;
            }
            origin = selected;
            downloads = new CellDownloads(this, origin);
        }
        if (!onDevice) getPreferences(MODE_PRIVATE).edit().putString(CONNECTION, address).apply();
        connect();
    }

    private void connect() {
        root.removeCallbacks(slowMirror);
        cancelPageRequests();
        if (!CellNetwork.available(this, origin)) {
            Log.w(LOG_TAG, "Desktop VPN route unavailable.");
            loadFailed = true;
            showStatus("The desktop VPN route is unavailable. Connect Tailscale on this phone and retry.", true);
            return;
        }
        if (workspace == null && webView != null && status.getVisibility() == View.VISIBLE) {
            // An explicit retry owns a new view. A late completion from the
            // previous attempt cannot dismiss its status or change the page.
            WebView previous = webView;
            webView = null;
            root.removeView(previous);
            previous.destroy();
        }
        if (webView == null) makeWebView();
        loadFailed = false;
        showStatus("Connecting to H.U.M.A.N…", false);
        if (workspace == null) root.postDelayed(slowMirror, MIRROR_WAIT_MS);
        webView.loadUrl(origin.toString() + "/");
    }

    private void connectionFailed() {
        root.removeCallbacks(slowMirror);
        loadFailed = true;
        cancelPageRequests();
        showStatus(onDevice ? "The phone workspace could not open. Check the CPU engine and retry." : workspace == null
                ? "Mirror is unavailable. Connect Tailscale and keep the shared desktop window open."
                : "The installed workspace could not open. Retry or change your API connection.", true);
    }

    private boolean sameOrigin(Uri address) {
        Uri selected = origin;
        return selected != null && address != null && DesktopAddress.sameOrigin(selected.toString(), address.toString());
    }

    boolean trustedPage(WebView view) {
        return view != null && view == webView && !loadFailed && !isFinishing() && !isDestroyed()
                && origin != null && DesktopAddress.sameOrigin(origin.toString(), view.getUrl());
    }

    private void cancelPageRequests() {
        cancelFilePicker();
        if (downloads != null) downloads.pageChanged();
        if (cameraHeader != null) cameraHeader.pageChanged(null);
    }

    private final class CellWebViewClient extends WebViewClient {
        @Override
        public void onPageStarted(WebView view, String url, Bitmap favicon) {
            if (view == webView) cancelPageRequests();
        }

        @Override
        public void onScaleChanged(WebView view, float oldScale, float newScale) {
            if (view == webView && cameraHeader != null) cameraHeader.onScaleChanged(view, newScale);
        }

        @Override
        public WebResourceResponse shouldInterceptRequest(WebView view, WebResourceRequest request) {
            Uri address = request.getUrl();
            boolean http = "http".equals(address.getScheme()) || "https".equals(address.getScheme());
            if (view != webView || (http ? !sameOrigin(address) || !CellNetwork.available(MainActivity.this, origin)
                    : !"data".equals(address.getScheme()))) {
                return new WebResourceResponse("text/plain", "UTF-8", 403, "Forbidden",
                        Collections.emptyMap(), new ByteArrayInputStream(new byte[0]));
            }
            if (http && workspace != null) {
                return workspace.serve(request, "https".equals(address.getScheme()));
            }
            return null;
        }

        @Override
        public boolean shouldOverrideUrlLoading(WebView view, WebResourceRequest request) {
            if (view != webView) return true;
            Uri address = request.getUrl();
            if (workspace != null && sameOrigin(address) && "/cell-connection".equals(address.getPath())) {
                if (request.isForMainFrame() && request.hasGesture()) chooseDesktop();
                return true;
            }
            if (sameOrigin(address)) return false;
            if (!request.isForMainFrame()) return true;
            if (request.hasGesture() && DesktopAddress.browserLink(address.toString())) {
                try {
                    startActivity(new Intent(Intent.ACTION_VIEW, address).addCategory(Intent.CATEGORY_BROWSABLE));
                } catch (ActivityNotFoundException | SecurityException error) {
                    toast("No browser is available for that link.");
                }
            }
            return true;
        }

        @Override
        public void onPageFinished(WebView view, String url) {
            if (trustedPage(view) && sameOrigin(Uri.parse(url))) {
                root.removeCallbacks(slowMirror);
                status.setVisibility(View.GONE);
                view.setImportantForAccessibility(View.IMPORTANT_FOR_ACCESSIBILITY_AUTO);
                if ("/".equals(Uri.parse(url).getPath())) {
                    Log.i(LOG_TAG, workspace == null ? "Mirror page loaded." : "Installed workspace loaded.");
                    if (cameraHeader != null) cameraHeader.pageChanged(view);
                    downloads.installBlobSupport(view);
                }
            }
        }

        @Override
        public void onReceivedError(WebView view, WebResourceRequest request, WebResourceError error) {
            if (view == webView && request.isForMainFrame()) connectionFailed();
        }

        @Override
        public void onReceivedHttpError(WebView view, WebResourceRequest request, WebResourceResponse response) {
            if (view == webView && request.isForMainFrame()) connectionFailed();
        }

        @Override
        public boolean onRenderProcessGone(WebView view, RenderProcessGoneDetail detail) {
            if (view != webView) return true;
            cancelFilePicker();
            downloads.close();
            downloads = new CellDownloads(MainActivity.this, origin);
            root.removeView(view);
            view.destroy();
            webView = null;
            connectionFailed();
            return true;
        }
    }

    private final class CellChromeClient extends WebChromeClient {
        @Override
        public boolean onShowFileChooser(WebView view, ValueCallback<Uri[]> callback, FileChooserParams params) {
            boolean many = params.getMode() == FileChooserParams.MODE_OPEN_MULTIPLE;
            if (!trustedPage(view) || documents.pending() || (!many && params.getMode() != FileChooserParams.MODE_OPEN)) {
                callback.onReceiveValue(null);
                return true;
            }
            int request = documents.begin(callback, many);
            // Chemical structure extensions rarely have an Android MIME mapping.
            Intent picker = new Intent(Intent.ACTION_OPEN_DOCUMENT)
                    .addCategory(Intent.CATEGORY_OPENABLE)
                    .setType("*/*")
                    .putExtra(Intent.EXTRA_ALLOW_MULTIPLE, many)
                    .addFlags(Intent.FLAG_GRANT_READ_URI_PERMISSION);
            try {
                startActivityForResult(picker, request);
            } catch (ActivityNotFoundException | SecurityException error) {
                cancelFilePicker();
                toast("No document picker is available.");
            }
            return true;
        }

        @Override
        public void onShowCustomView(View view, CustomViewCallback callback) {
            if (customView != null) {
                callback.onCustomViewHidden();
                return;
            }
            customView = view;
            if (cameraHeader != null) cameraHeader.customView(true);
            customViewCallback = callback;
            root.addView(view, new FrameLayout.LayoutParams(-1, -1));
            immersive();
        }

        @Override
        public void onHideCustomView() {
            closeCustomView();
        }
    }

    private void closeCustomView() {
        if (customView == null) return;
        root.removeView(customView);
        customView = null;
        if (cameraHeader != null) cameraHeader.customView(false);
        customViewCallback.onCustomViewHidden();
        customViewCallback = null;
        immersive();
    }

    private void cancelFilePicker() {
        ValueCallback<Uri[]> callback = documents.cancel();
        if (callback != null) callback.onReceiveValue(null);
    }

    private boolean allowedDocuments(int request, Uri[] files) {
        if (!trustedPage(webView) || files == null || !documents.accepts(request, files.length)) return false;
        for (Uri uri : files) {
            if (uri == null || !"content".equals(uri.getScheme()) || uri.getAuthority() == null || uri.getAuthority().isEmpty()
                    || checkUriPermission(uri, android.os.Process.myPid(), android.os.Process.myUid(),
                    Intent.FLAG_GRANT_READ_URI_PERMISSION) != PackageManager.PERMISSION_GRANTED) return false;
        }
        return true;
    }

    @Override
    protected void onActivityResult(int request, int result, Intent data) {
        super.onActivityResult(request, result, data);
        if (!documents.matches(request)) return;
        Uri[] selection = null;
        if (result == RESULT_OK && data != null) {
            try {
                Uri[] files = WebChromeClient.FileChooserParams.parseResult(result, data);
                if (allowedDocuments(request, files)) selection = files;
            } catch (RuntimeException ignored) {
                // A malformed picker response or a revoked grant is a cancelled choice.
            }
        }
        ValueCallback<Uri[]> callback = documents.take(request);
        if (callback != null) callback.onReceiveValue(selection);
    }

    @Override
    protected void onSaveInstanceState(Bundle state) {
        super.onSaveInstanceState(state);
        // Never persist a URI or a callback from the previous document.
        state.putInt(LAST_FILE_REQUEST, documents.lastId());
    }

    private void immersive() {
        if (Build.VERSION.SDK_INT >= 30) {
            WindowInsetsController controller = getWindow().getInsetsController();
            if (controller != null) {
                controller.setSystemBarsBehavior(WindowInsetsController.BEHAVIOR_SHOW_TRANSIENT_BARS_BY_SWIPE);
                controller.hide(WindowInsets.Type.systemBars());
            }
        } else {
            hideBarsOnAndroid10();
        }
    }

    // Android 10 predates WindowInsetsController.
    @SuppressWarnings("deprecation")
    private void hideBarsOnAndroid10() {
        getWindow().getDecorView().setSystemUiVisibility(View.SYSTEM_UI_FLAG_IMMERSIVE_STICKY
                | View.SYSTEM_UI_FLAG_FULLSCREEN | View.SYSTEM_UI_FLAG_HIDE_NAVIGATION
                | View.SYSTEM_UI_FLAG_LAYOUT_FULLSCREEN | View.SYSTEM_UI_FLAG_LAYOUT_HIDE_NAVIGATION);
    }

    @Override
    public void onWindowFocusChanged(boolean focused) {
        super.onWindowFocusChanged(focused);
        if (focused) immersive();
    }

    @Override
    public void onConfigurationChanged(Configuration configuration) {
        super.onConfigurationChanged(configuration);
        immersive();
    }

    // Keep the API 33 dispatcher types out of class loading on Android 10–12L.
    private static final class Android13Back {
        static Runnable register(MainActivity activity) {
            OnBackInvokedDispatcher dispatcher = activity.getOnBackInvokedDispatcher();
            OnBackInvokedCallback callback = activity::navigateBack;
            dispatcher.registerOnBackInvokedCallback(OnBackInvokedDispatcher.PRIORITY_DEFAULT, callback);
            return () -> dispatcher.unregisterOnBackInvokedCallback(callback);
        }
    }

    private void navigateBack() {
        if (customView != null) closeCustomView();
        else if (webView != null && webView.canGoBack()) webView.goBack();
        else if (workspace != null) moveTaskToBack(true);
        else chooseDesktop();
    }

    // Android 10–12L deliver Back through Activity instead of the dispatcher.
    @Override
    @SuppressWarnings("deprecation")
    public void onBackPressed() {
        if (origin == null) super.onBackPressed();
        else navigateBack();
    }

    void toast(String message) {
        runOnUiThread(() -> Toast.makeText(this, message, Toast.LENGTH_LONG).show());
    }

    @Override
    protected void onDestroy() {
        root.removeCallbacks(slowMirror);
        if (unregisterBack != null) unregisterBack.run();
        cancelFilePicker();
        if (downloads != null) downloads.close();
        if (webView != null) webView.destroy();
        super.onDestroy();
    }
}
