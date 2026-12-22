package org.aicanada.human.cell;

import android.app.Notification;
import android.app.NotificationChannel;
import android.app.NotificationManager;
import android.app.PendingIntent;
import android.app.Service;
import android.content.Context;
import android.content.Intent;
import android.os.IBinder;
import android.util.Log;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.security.SecureRandom;

/** Started only by the standalone activity. Never exports a service or a session token. */
public final class PhoneEngineService extends Service {
    private static final String CHANNEL = "phone-engine";
    private static final String TAG = "HumanPhoneEngine";
    private static final String STARTING = "Starting H.U.M.A.N on this phone…";
    private static final Object ENGINE_LIFETIME = new Object();
    private static volatile String status = STARTING;
    private static volatile String session;
    private static volatile boolean failed;
    private volatile boolean stopping;
    private volatile Process process;
    private Thread worker;

    static void start(Context context) {
        if (failed) status = STARTING;
        failed = false;
        context.startForegroundService(new Intent(context, PhoneEngineService.class));
    }

    static String status() { return status; }
    static boolean failed() { return failed; }
    static String cookie() {
        String value = session;
        return value == null ? null : "HumanPhone=" + value;
    }

    @Override
    public void onCreate() {
        super.onCreate();
        NotificationManager manager = getSystemService(NotificationManager.class);
        manager.createNotificationChannel(new NotificationChannel(CHANNEL,
                "Phone CPU engine", NotificationManager.IMPORTANCE_LOW));
        Intent open = new Intent(this, MainActivity.class)
                .addFlags(Intent.FLAG_ACTIVITY_CLEAR_TOP | Intent.FLAG_ACTIVITY_SINGLE_TOP);
        Notification notification = new Notification.Builder(this, CHANNEL)
                .setSmallIcon(R.drawable.app_mark)
                .setContentTitle("H.U.M.A.N • Phone CPU")
                .setContentText("Local workspace active. Open the phone engine menu to stop.")
                .setContentIntent(PendingIntent.getActivity(this, 0, open, PendingIntent.FLAG_IMMUTABLE))
                .setOngoing(true).build();
        startForeground(4184, notification);
    }

    @Override
    public int onStartCommand(Intent intent, int flags, int startId) {
        if (worker == null) {
            worker = new Thread(this::run, "human-phone-engine");
            worker.start();
        }
        return START_NOT_STICKY;
    }

    private void progress(String message) {
        if (stopping) return;
        status = message;
        Log.i(TAG, message);
    }

    private void run() {
        // A rapid reopen waits for the previous listener to release the port.
        synchronized (ENGINE_LIFETIME) {
            if (!stopping) serve();
        }
    }

    private void serve() {
        try {
            byte[] random = new byte[32];
            new SecureRandom().nextBytes(random);
            String secret = PhoneRuntime.hex(random);
            process = new PhoneRuntime(this, this::progress).launch();
            // This private pipe is the lifetime of the phone session. Closing
            // it asks Python to release the listener and exit its own runtime.
            try (OutputStream pipe = process.getOutputStream();
                 BufferedReader reader = new BufferedReader(new InputStreamReader(
                         process.getInputStream(), StandardCharsets.UTF_8))) {
                if (stopping) return;
                pipe.write((secret + "\n").getBytes(StandardCharsets.US_ASCII));
                pipe.flush();
                String line;
                while ((line = reader.readLine()) != null) {
                    if (!stopping && line.startsWith("H.U.M.A.N Phone CPU engine ")
                            && line.contains(DesktopAddress.EMBEDDED + "/")) {
                        progress("Phone CPU ready.");
                        session = secret;
                    }
                }
            }
            int result = process.waitFor();
            if (!stopping) Log.w(TAG, "Phone process exited with status " + result);
        } catch (Exception failure) {
            if (!stopping) Log.e(TAG, "Phone startup failed: " + failure.getClass().getSimpleName());
        } finally {
            if (process != null && process.isAlive()) process.destroy();
            session = null;
            if (!stopping) {
                progress("The phone engine stopped. Retry to open a new local session.");
                failed = true;
                stopSelf();
            }
        }
    }

    @Override
    public void onDestroy() {
        stopping = true;
        session = null;
        if (!failed) status = STARTING;
        Process active = process;
        if (active != null) {
            try {
                active.getOutputStream().close();
            } catch (IOException alreadyClosed) {
                Log.i(TAG, "Phone session already closed.");
            }
        } else if (worker != null) {
            worker.interrupt();
        }
        super.onDestroy();
    }

    @Override
    public IBinder onBind(Intent intent) { return null; }
}
