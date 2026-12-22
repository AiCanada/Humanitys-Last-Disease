package org.aicanada.human.cell;

import java.net.URI;
import java.net.URISyntaxException;

/** Desktop Tailscale endpoints and the independent app's phone CPU engine. */
final class DesktopAddress {
    static final String PHONE_CPU = "http://127.0.0.1:4181";
    // Private to the bundled application. Never accept it as a user-entered address.
    static final String EMBEDDED = "http://127.0.0.1:4184";
    private DesktopAddress() { }

    /** Match the canonical origin exactly, including its role-specific port. */
    static boolean sameOrigin(String origin, String value) {
        if (origin == null || value == null || value.indexOf('\\') != -1) return false;
        try {
            URI uri = new URI(value);
            return uri.getHost() != null && uri.getRawUserInfo() == null
                    && ("http".equals(uri.getScheme()) || "https".equals(uri.getScheme()))
                    && origin.equals(uri.getScheme() + "://" + uri.getRawAuthority());
        } catch (URISyntaxException invalid) {
            return false;
        }
    }

    static boolean browserLink(String value) {
        if (value == null) return false;
        try {
            URI uri = new URI(value);
            return uri.getRawUserInfo() == null && uri.getHost() != null
                    && ("https".equals(uri.getScheme()) || "http".equals(uri.getScheme()));
        } catch (URISyntaxException invalid) {
            return false;
        }
    }

    static String parse(String value) {
        return parse(value, false);
    }

    static String parse(String value, boolean independent) {
        String address = value == null ? "" : value.trim();
        if (independent && (PHONE_CPU.equals(address) || (PHONE_CPU + "/").equals(address))) return PHONE_CPU;
        int port = independent ? 4180 : 4177;
        if (address.startsWith("http://")) {
            try {
                URI url = new URI(address);
                if (url.getPort() != port && (independent || url.getPort() != 4182)) return null;
                if (url.getRawUserInfo() != null || url.getRawQuery() != null
                        || !url.getRawAuthority().equals(url.getHost() + ":" + url.getPort())
                        || !("".equals(url.getRawPath()) || "/".equals(url.getRawPath()))) return null;
                port = url.getPort();
                address = url.getHost();
            } catch (URISyntaxException error) {
                return null;
            }
        }
        if (address == null) return null;
        String[] parts = address.split("\\.", -1);
        if (parts.length != 4) return null;
        int[] octets = new int[4];
        for (int i = 0; i < parts.length; i++) {
            if (!parts[i].matches("0|[1-9][0-9]{0,2}")) return null;
            octets[i] = Integer.parseInt(parts[i]);
            if (octets[i] > 255) return null;
        }
        if (octets[0] != 100 || octets[1] < 64 || octets[1] > 127) return null;
        return "http://" + address + ":" + port;
    }
}
