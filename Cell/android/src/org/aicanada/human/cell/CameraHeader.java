package org.aicanada.human.cell;

import android.graphics.Insets;
import android.graphics.Rect;
import android.view.DisplayCutout;
import android.view.View;
import android.view.WindowInsets;
import android.webkit.WebView;

/**
 * Keep the normal safe area until a loaded workspace has actually fitted
 * its two header groups around this window's top cutout. Android 11+.
 */
final class CameraHeader implements View.OnApplyWindowInsetsListener {
    private final View root;
    private WebView page;
    private boolean zoomed;
    private boolean customView;
    private int revision;
    private int width;
    private Rect proposed;
    private boolean fitted;

    CameraHeader(View root) {
        this.root = root;
        root.setOnApplyWindowInsetsListener(this);
        root.addOnLayoutChangeListener((v, l, t, r, b, oldL, oldT, oldR, oldB) -> {
            // Layout may be later than dispatch of the very first insets.
            if (r - l != oldR - oldL || b - t != oldB - oldT) v.requestApplyInsets();
        });
    }

    void pageChanged(WebView workspace) {
        revision++;
        fitted = false;
        proposed = null;
        page = workspace;
        zoomed = false;
        root.requestApplyInsets();
    }

    void customView(boolean shown) {
        customView = shown;
        root.requestApplyInsets();
    }

    void onScaleChanged(WebView view, float scale) {
        if (view != page) return;
        boolean enlarged = Math.abs(scale - root.getResources().getDisplayMetrics().density) > 0.03f;
        if (enlarged == zoomed) return;
        zoomed = enlarged;
        root.requestApplyInsets();
    }

    @Override
    public WindowInsets onApplyWindowInsets(View view, WindowInsets insets) {
        Insets bars = insets.getInsets(WindowInsets.Type.systemBars() | WindowInsets.Type.ime());
        Insets safe = insets.getInsets(WindowInsets.Type.systemBars() | WindowInsets.Type.ime()
                | WindowInsets.Type.displayCutout());
        DisplayCutout cutout = insets.getDisplayCutout();
        Rect top = null;
        if (page != null && !customView && !zoomed && cutout != null && safe.top > 0
                && bars.top == 0 && safe.left == 0 && safe.right == 0
                && !insets.isVisible(WindowInsets.Type.ime()) && view.getWidth() < view.getHeight()) {
            Rect bounds = cutout.getBoundingRectTop();
            if (!bounds.isEmpty() && bounds.left > 0 && bounds.right < view.getWidth()
                    && bounds.top >= 0 && bounds.bottom <= safe.top) {
                top = new Rect(bounds.left, 0, bounds.right, safe.top);
            }
        }
        if (top != null && (width != view.getWidth() || !top.equals(proposed))) {
            fit(top, view.getWidth());
        } else if (top == null && proposed != null) {
            revision++;
            fitted = false;
            proposed = null;
            if (page != null) page.evaluateJavascript("window.gameCameraHeader?.()", null);
        }
        view.setPadding(safe.left, fitted ? 0 : safe.top, safe.right, safe.bottom);
        return insets;
    }

    private void fit(Rect bounds, int pixels) {
        final int request = ++revision;
        final WebView target = page;
        width = pixels;
        proposed = bounds;
        fitted = false;
        // Send only geometry, with no callable native interface. Older Mirror
        // pages without a fitting function retain their original safe padding.
        String script = "window.gameCameraHeader?.(" + pixels + "," + bounds.left + ","
                + bounds.right + "," + bounds.bottom + ")";
        target.evaluateJavascript(script, result -> {
            if (request != revision || page != target || !"true".equals(result)) return;
            fitted = true;
            root.requestApplyInsets();
        });
    }
}
