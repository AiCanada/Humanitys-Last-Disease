package org.aicanada.human.cell;

final class DesktopAddressTest {
    private static void expect(String input, String expected) {
        String actual = DesktopAddress.parse(input);
        if (!java.util.Objects.equals(actual, expected)) throw new AssertionError("Unexpected address: " + input);
    }

    public static void main(String[] args) {
        expect("100.64.0.1", "http://100.64.0.1:4177");
        expect(" 100.127.255.254 ", "http://100.127.255.254:4177");
        expect("http://100.80.1.2:4177/", "http://100.80.1.2:4177");
        expect("http://100.80.1.2:4177/#home", "http://100.80.1.2:4177");
        for (String input : new String[]{null, "", "127.0.0.1", "192.168.1.2", "100.63.1.2",
                "100.128.1.2", "100.80.256.2", "100.080.1.2", "100.80.1", "example.org",
                "https://100.80.1.2:4177/", "http://100.80.1.2:4179/", "http://100.80.1.2:4177/api/start",
                "http://100.80.1.2:4177/?x=1", "http://name@100.80.1.2:4177/"}) expect(input, null);
        System.out.println("Desktop address checks passed");
    }
}
