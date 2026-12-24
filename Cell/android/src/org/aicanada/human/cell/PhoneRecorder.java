package org.aicanada.human.cell;

import android.net.Uri;
import android.webkit.RenderProcessGoneDetail;
import android.webkit.WebMessage;
import android.webkit.WebMessagePort;
import android.webkit.WebSettings;
import android.webkit.WebView;
import android.webkit.WebViewClient;

/** A local encoder for Android WebViews whose connected page lacks WebCodecs.
 * The encoder receives rendered pixels only. It cannot load network or phone files. */
final class PhoneRecorder {
    private final MainActivity activity;
    private final Uri origin;
    private WebView encoder;
    private int pageVersion;

    PhoneRecorder(MainActivity activity, Uri origin) {
        this.activity = activity;
        this.origin = origin;
    }

    void connect(WebView page) {
        if (!"http".equals(origin.getScheme())) return;
        int version = pageVersion;
        page.evaluateJavascript("!window.VideoEncoder && !!window.gameMovie?.setPhoneEncoder"
                + " && !window.__phoneMovieConnected", supported -> {
            if (version != pageVersion || !"true".equals(supported) || !activity.trustedPage(page)) return;
            if (encoder != null) encoder.destroy();
            WebView local = encoder = new WebView(activity);
            WebSettings settings = local.getSettings();
            settings.setBlockNetworkLoads(true);
            settings.setAllowFileAccess(false);
            settings.setAllowContentAccess(false);
            settings.setJavaScriptEnabled(true);
            local.setWebViewClient(new WebViewClient() {
                @Override
                public void onPageFinished(WebView view, String url) {
                    if (version != pageVersion || encoder != view || !activity.trustedPage(page)) return;
                    String script = CellDownloads.readScript(activity, "mp4.js") + "\n;"
                            + CellDownloads.readScript(activity, "encoder.js");
                    view.evaluateJavascript(script, ignored -> {
                        if (version != pageVersion || encoder != view || !page.isAttachedToWindow()
                                || !activity.trustedPage(page)) return;
                        WebMessagePort[] ports = page.createWebMessageChannel();
                        view.postWebMessage(new WebMessage("encode", new WebMessagePort[]{ports[0]}),
                                Uri.parse(PhoneWorkspace.LOCAL));
                        page.postWebMessage(new WebMessage("human-cell-video", new WebMessagePort[]{ports[1]}), origin);
                    });
                }

                @Override
                public boolean onRenderProcessGone(WebView view, RenderProcessGoneDetail detail) {
                    if (encoder == view) {
                        encoder = null;
                        view.destroy();
                    }
                    return true;
                }
            });
            String localUrl = PhoneWorkspace.LOCAL + "/encoder";
            local.loadDataWithBaseURL(localUrl, "<!doctype html><meta http-equiv=\"Content-Security-Policy\" "
                    + "content=\"default-src 'none'\">", "text/html", "UTF-8", localUrl);
        });
    }

    void disconnect() {
        pageVersion++;
        if (encoder != null) encoder.destroy();
        encoder = null;
    }
}
