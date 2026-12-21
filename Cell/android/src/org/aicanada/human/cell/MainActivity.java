package org.aicanada.human.cell;

import android.app.Activity;
import android.app.AlertDialog;
import android.content.ActivityNotFoundException;
import android.content.Intent;
import android.content.res.Configuration;
import android.graphics.Color;
import android.net.Uri;
import android.os.Build;
import android.os.Bundle;
import android.text.InputType;
import android.view.DisplayCutout;
import android.view.Gravity;
import android.view.View;
import android.view.WindowInsets;
import android.view.WindowInsetsController;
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

import java.io.ByteArrayInputStream;
import java.util.Collections;

/** The desktop's responsive Game UI in a dedicated Android window. */
public final class MainActivity extends Activity {
    private static final int FILE_REQUEST = 501;
    private static final int BACKGROUND = Color.rgb(12, 24, 39);
    private static final String CONNECTION = "desktop_connection";

    private volatile Uri origin;
    private FrameLayout root;
    private WebView webView;
    private LinearLayout status;
    private TextView statusText;
    private Button retry;
    private Button changeDesktop;
    private ValueCallback<Uri[]> fileCallback;
    private CellDownloads downloads;
    private View customView;
    private WebChromeClient.CustomViewCallback customViewCallback;
    private boolean loadFailed;

    @Override
    protected void onCreate(Bundle state) {
        super.onCreate(state);
        root = new FrameLayout(this);
        root.setBackgroundColor(BACKGROUND);
        if (Build.VERSION.SDK_INT >= 30) {
            getWindow().setDecorFitsSystemWindows(false);
            root.setOnApplyWindowInsetsListener((view, insets) -> {
                DisplayCutout cutout = insets.getDisplayCutout();
                int bottom = insets.getInsets(WindowInsets.Type.ime()).bottom;
                view.setPadding(cutout == null ? 0 : cutout.getSafeInsetLeft(),
                        cutout == null ? 0 : cutout.getSafeInsetTop(),
                        cutout == null ? 0 : cutout.getSafeInsetRight(),
                        Math.max(bottom, cutout == null ? 0 : cutout.getSafeInsetBottom()));
                return insets;
            });
        }
        setContentView(root);
        makeStatus();
        String saved = getPreferences(MODE_PRIVATE).getString(CONNECTION, getString(R.string.cell_origin));
        String address = DesktopAddress.parse(saved);
        if (address == null) {
            showStatus("Connect to your H.U.M.A.N desktop over Tailscale.", false);
            chooseDesktop();
        } else {
            useDesktop(address);
        }
    }

    private void makeWebView() {
        webView = new WebView(this);
        webView.setBackgroundColor(BACKGROUND);
        WebSettings settings = webView.getSettings();
        settings.setJavaScriptEnabled(true);
        settings.setDomStorageEnabled(true);
        settings.setAllowFileAccess(false);
        settings.setAllowContentAccess(true); // Android's user-selected document URIs.
        settings.setMixedContentMode(WebSettings.MIXED_CONTENT_NEVER_ALLOW);
        settings.setJavaScriptCanOpenWindowsAutomatically(false);
        webView.setWebViewClient(new CellWebViewClient());
        webView.setWebChromeClient(new CellChromeClient());
        webView.setDownloadListener((url, agent, disposition, mime, length) ->
                downloads.download(webView, url, agent, disposition, mime));
        root.addView(webView, 0, new FrameLayout.LayoutParams(-1, -1));
    }

    private void makeStatus() {
        status = new LinearLayout(this);
        status.setOrientation(LinearLayout.VERTICAL);
        status.setGravity(Gravity.CENTER);
        status.setBackgroundColor(BACKGROUND);
        int margin = Math.round(28 * getResources().getDisplayMetrics().density);
        status.setPadding(margin, margin, margin, margin);
        statusText = new TextView(this);
        statusText.setTextColor(Color.WHITE);
        statusText.setTextSize(17);
        statusText.setGravity(Gravity.CENTER);
        status.addView(statusText, new LinearLayout.LayoutParams(-1, -2));
        retry = new Button(this);
        retry.setText("Retry");
        retry.setOnClickListener(view -> connect());
        status.addView(retry, new LinearLayout.LayoutParams(-2, -2));
        changeDesktop = new Button(this);
        changeDesktop.setText("Change desktop");
        changeDesktop.setOnClickListener(view -> chooseDesktop());
        status.addView(changeDesktop, new LinearLayout.LayoutParams(-2, -2));
        root.addView(status, new FrameLayout.LayoutParams(-1, -1));
    }

    private void showStatus(String message, boolean canRetry) {
        statusText.setText(message);
        retry.setVisibility(canRetry ? View.VISIBLE : View.GONE);
        changeDesktop.setVisibility(canRetry || origin == null ? View.VISIBLE : View.GONE);
        status.setVisibility(View.VISIBLE);
    }

    private void chooseDesktop() {
        EditText address = new EditText(this);
        address.setInputType(InputType.TYPE_CLASS_TEXT | InputType.TYPE_TEXT_VARIATION_URI);
        address.setSingleLine(true);
        address.setHint("100.x.y.z");
        if (origin != null) address.setText(origin.getHost());
        FrameLayout field = new FrameLayout(this);
        int padding = Math.round(24 * getResources().getDisplayMetrics().density);
        field.setPadding(padding, 0, padding, 0);
        field.addView(address, new FrameLayout.LayoutParams(-1, -2));
        AlertDialog dialog = new AlertDialog.Builder(this)
                .setTitle("Connect to H.U.M.A.N")
                .setMessage("Enter the desktop Tailscale IPv4 address or the Shared Cell mirror link.")
                .setView(field)
                .setPositiveButton("Connect", null)
                .setNegativeButton("Cancel", null)
                .create();
        dialog.setOnShowListener(ignored -> dialog.getButton(AlertDialog.BUTTON_POSITIVE).setOnClickListener(view -> {
            String selected = DesktopAddress.parse(address.getText().toString());
            if (selected == null) {
                address.setError("Enter a Tailscale IPv4 address or its port 4177 mirror link.");
                return;
            }
            dialog.dismiss();
            useDesktop(selected);
        }));
        dialog.show();
    }

    private void useDesktop(String address) {
        Uri selected = Uri.parse(address);
        if (!selected.equals(origin)) {
            if (downloads != null) downloads.close();
            if (webView != null) {
                root.removeView(webView);
                webView.destroy();
                webView = null;
            }
            origin = selected;
            downloads = new CellDownloads(this, origin);
        }
        getPreferences(MODE_PRIVATE).edit().putString(CONNECTION, address).apply();
        connect();
    }

    private void connect() {
        if (webView == null) makeWebView();
        loadFailed = false;
        showStatus("Connecting to H.U.M.A.N…", false);
        webView.loadUrl(origin.toString() + "/");
    }

    private void connectionFailed() {
        loadFailed = true;
        showStatus("H.U.M.A.N is unavailable. Connect Tailscale and keep the shared desktop window open.", true);
    }

    private boolean sameOrigin(Uri address) {
        Uri selected = origin;
        return selected != null && "http".equals(address.getScheme()) && selected.getHost().equals(address.getHost())
                && selected.getPort() == address.getPort() && address.getUserInfo() == null;
    }

    private final class CellWebViewClient extends WebViewClient {
        @Override
        public WebResourceResponse shouldInterceptRequest(WebView view, WebResourceRequest request) {
            Uri address = request.getUrl();
            if (("http".equals(address.getScheme()) || "https".equals(address.getScheme())) && !sameOrigin(address)) {
                return new WebResourceResponse("text/plain", "UTF-8", 403, "Forbidden",
                        Collections.emptyMap(), new ByteArrayInputStream(new byte[0]));
            }
            return null;
        }

        @Override
        public boolean shouldOverrideUrlLoading(WebView view, WebResourceRequest request) {
            Uri address = request.getUrl();
            if (sameOrigin(address)) return false;
            if (!request.isForMainFrame()) return true;
            if (request.hasGesture() && ("https".equals(address.getScheme()) || "http".equals(address.getScheme()))) {
                try {
                    startActivity(new Intent(Intent.ACTION_VIEW, address));
                } catch (ActivityNotFoundException error) {
                    toast("No browser is available for that link.");
                }
            }
            return true;
        }

        @Override
        public void onPageFinished(WebView view, String url) {
            if (!loadFailed && sameOrigin(Uri.parse(url))) {
                status.setVisibility(View.GONE);
                downloads.installBlobSupport(view);
            }
        }

        @Override
        public void onReceivedError(WebView view, WebResourceRequest request, WebResourceError error) {
            if (request.isForMainFrame()) connectionFailed();
        }

        @Override
        public void onReceivedHttpError(WebView view, WebResourceRequest request, WebResourceResponse response) {
            if (request.isForMainFrame()) connectionFailed();
        }

        @Override
        public boolean onRenderProcessGone(WebView view, RenderProcessGoneDetail detail) {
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
            if (fileCallback != null) fileCallback.onReceiveValue(null);
            fileCallback = callback;
            // Chemical structure extensions rarely have an Android MIME mapping.
            Intent picker = new Intent(Intent.ACTION_OPEN_DOCUMENT)
                    .addCategory(Intent.CATEGORY_OPENABLE)
                    .setType("*/*")
                    .putExtra(Intent.EXTRA_ALLOW_MULTIPLE, params.getMode() == FileChooserParams.MODE_OPEN_MULTIPLE)
                    .addFlags(Intent.FLAG_GRANT_READ_URI_PERMISSION);
            try {
                startActivityForResult(picker, FILE_REQUEST);
            } catch (ActivityNotFoundException error) {
                fileCallback.onReceiveValue(null);
                fileCallback = null;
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
        customViewCallback.onCustomViewHidden();
        customViewCallback = null;
        immersive();
    }

    @Override
    protected void onActivityResult(int request, int result, Intent data) {
        super.onActivityResult(request, result, data);
        if (request == FILE_REQUEST && fileCallback != null) {
            Uri[] files = WebChromeClient.FileChooserParams.parseResult(result, data);
            fileCallback.onReceiveValue(files);
            fileCallback = null;
        }
    }

    private void immersive() {
        if (Build.VERSION.SDK_INT >= 30) {
            WindowInsetsController controller = getWindow().getInsetsController();
            if (controller != null) {
                controller.setSystemBarsBehavior(WindowInsetsController.BEHAVIOR_SHOW_TRANSIENT_BARS_BY_SWIPE);
                controller.hide(WindowInsets.Type.systemBars());
            }
        } else {
            getWindow().getDecorView().setSystemUiVisibility(View.SYSTEM_UI_FLAG_IMMERSIVE_STICKY
                    | View.SYSTEM_UI_FLAG_FULLSCREEN | View.SYSTEM_UI_FLAG_HIDE_NAVIGATION
                    | View.SYSTEM_UI_FLAG_LAYOUT_FULLSCREEN | View.SYSTEM_UI_FLAG_LAYOUT_HIDE_NAVIGATION);
        }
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

    @Override
    public void onBackPressed() {
        if (customView != null) closeCustomView();
        else if (webView != null && webView.canGoBack()) webView.goBack();
        else if (origin != null) chooseDesktop();
        else super.onBackPressed();
    }

    void toast(String message) {
        runOnUiThread(() -> Toast.makeText(this, message, Toast.LENGTH_LONG).show());
    }

    @Override
    protected void onDestroy() {
        if (fileCallback != null) fileCallback.onReceiveValue(null);
        if (downloads != null) downloads.close();
        if (webView != null) webView.destroy();
        super.onDestroy();
    }
}
