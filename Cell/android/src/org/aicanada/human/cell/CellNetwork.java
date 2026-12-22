package org.aicanada.human.cell;

import android.content.Context;
import android.net.ConnectivityManager;
import android.net.LinkAddress;
import android.net.LinkProperties;
import android.net.Network;
import android.net.NetworkCapabilities;
import android.net.RouteInfo;
import android.net.Uri;

import java.net.Inet4Address;
import java.net.InetAddress;
import java.net.UnknownHostException;

/** A carrier can use the same numeric address range as the desktop VPN. */
final class CellNetwork {
    private CellNetwork() { }

    static boolean available(Context context, Uri origin) {
        if (origin == null) return false;
        String selected = origin.toString();
        if (PhoneWorkspace.LOCAL.equals(selected) || DesktopAddress.EMBEDDED.equals(selected)
                || DesktopAddress.PHONE_CPU.equals(selected)) return true;
        if (!selected.equals(DesktopAddress.parse(selected, origin.getPort() == 4180))) return false;
        try {
            ConnectivityManager manager = context.getSystemService(ConnectivityManager.class);
            Network active = manager.getActiveNetwork();
            if (active == null) return false;
            NetworkCapabilities capabilities = manager.getNetworkCapabilities(active);
            if (capabilities == null || !capabilities.hasTransport(NetworkCapabilities.TRANSPORT_VPN)) {
                return false;
            }
            LinkProperties links = manager.getLinkProperties(active);
            if (links == null) return false;
            // DesktopAddress.parse accepts only canonical numeric IPv4 hosts.
            // Build the target locally without a DNS lookup.
            String[] octets = origin.getHost().split("\\.");
            byte[] address = new byte[4];
            for (int i = 0; i < address.length; i++) address[i] = (byte)Integer.parseInt(octets[i]);
            InetAddress target = InetAddress.getByAddress(address);
            boolean assigned = false;
            for (LinkAddress link : links.getLinkAddresses()) {
                InetAddress local = link.getAddress();
                if (local.equals(target)) return false;
                if (local instanceof Inet4Address && DesktopAddress.parse(local.getHostAddress()) != null) {
                    assigned = true;
                }
            }
            if (assigned) {
                for (RouteInfo route : links.getRoutes()) {
                    if (route.matches(target)) return active.equals(manager.getActiveNetwork());
                }
            }
        } catch (SecurityException | UnknownHostException unavailable) {
            return false;
        }
        return false;
    }
}
