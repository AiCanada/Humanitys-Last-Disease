package org.aicanada.human.cell;

import java.net.URI;
import java.net.URISyntaxException;

/** A desktop Cell connection may use only a numeric Tailscale IPv4 address. */
final class DesktopAddress {
    private DesktopAddress() { }

    static String parse(String value) {
        String address = value == null ? "" : value.trim();
        if (address.startsWith("http://")) {
            try {
                URI url = new URI(address);
                if (url.getPort() != 4177 || url.getRawUserInfo() != null || url.getRawQuery() != null
                        || !("".equals(url.getRawPath()) || "/".equals(url.getRawPath()))) return null;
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
        return "http://" + address + ":4177";
    }
}
