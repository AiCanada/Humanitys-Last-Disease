package org.aicanada.human.cell;

final class DesktopAddressTest {
    private static void expect(String input, String expected) {
        String actual = DesktopAddress.parse(input);
        if (!java.util.Objects.equals(actual, expected)) throw new AssertionError("Unexpected address: " + input);
    }

    private static void expectApp(String input, String expected) {
        String actual = DesktopAddress.parse(input, true);
        if (!java.util.Objects.equals(actual, expected)) throw new AssertionError("Unexpected API address: " + input);
    }

    public static void main(String[] args) {
        expect("100.64.0.1", "http://100.64.0.1:4177");
        expect(" 100.127.255.254 ", "http://100.127.255.254:4177");
        expect("http://100.80.1.2:4177/", "http://100.80.1.2:4177");
        expect("http://100.80.1.2:4177/#home", "http://100.80.1.2:4177");
        expect("http://100.80.1.2:4182/", "http://100.80.1.2:4182");
        expect("http://100.80.1.2:4180/", null);
        expectApp("100.80.1.2", "http://100.80.1.2:4180");
        expectApp("http://100.80.1.2:4180/", "http://100.80.1.2:4180");
        expectApp("http://127.0.0.1:4181", DesktopAddress.PHONE_CPU);
        expectApp("http://127.0.0.1:4181/", DesktopAddress.PHONE_CPU);
        expect("http://127.0.0.1:4181", null);
        expect(DesktopAddress.EMBEDDED, null);
        expectApp(DesktopAddress.EMBEDDED, null);
        String local = DesktopAddress.EMBEDDED;
        if (!DesktopAddress.sameOrigin(local, local + "/api/library?q=one%20two#machines")) {
            throw new AssertionError("Rejected standalone app request");
        }
        for (String other : new String[]{null, "content://documents", "file:///data", "javascript:void(0)",
                "http://127.0.0.1:4181/", "http://127.0.0.1:4182/", "http://127.0.0.1:04184/",
                "http://user@127.0.0.1:4184/", "https://127.0.0.1:4184/", "http://127.0.0.1:4184\\@example.org/"}) {
            if (DesktopAddress.sameOrigin(local, other)) throw new AssertionError("Unexpected app origin");
        }
        if (DesktopAddress.browserLink("intent://app") || DesktopAddress.browserLink("file:///data")
                || DesktopAddress.browserLink("https://name@example.org")
                || !DesktopAddress.browserLink("https://example.org/")) throw new AssertionError("External link check");
        for (String input : new String[]{"http://100.80.1.2:4177", "http://100.80.1.2:4182",
                "http://100.80.1.2:4180/shared-navigation", "http://name@100.80.1.2:4180",
                "http://100.80.1.2:4180/?q=x", "https://100.80.1.2:4180", "127.0.0.1",
                "http://127.0.0.1:4181/api/start", "http://127.0.0.1:4181/?q=x",
                "http://127.0.0.2:4181", "http://127.0.0.1:4180", "http://localhost:4181"}) expectApp(input, null);
        for (String input : new String[]{null, "", "127.0.0.1", "192.168.1.2", "100.63.1.2",
                "100.128.1.2", "100.80.256.2", "100.080.1.2", "100.80.1", "example.org",
                "https://100.80.1.2:4177/", "http://100.80.1.2:4179/", "http://100.80.1.2:4177/api/start",
                "http://100.80.1.2:4177/?x=1", "http://name@100.80.1.2:4177/"}) expect(input, null);
        System.out.println("Desktop address checks passed");
    }
}
