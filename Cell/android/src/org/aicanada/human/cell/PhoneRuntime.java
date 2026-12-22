package org.aicanada.human.cell;

import android.content.Context;
import android.content.res.AssetManager;
import android.system.ErrnoException;
import android.system.Os;

import java.io.BufferedReader;
import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPInputStream;

/** Install application data privately. Executables reside in Android's signed native library directory. */
final class PhoneRuntime {
    interface Progress { void show(String message); }

    private final AssetManager assets;
    private final Path storage;
    private final String libraries;
    private final byte[] buffer = new byte[128 * 1024];
    private final Progress progress;

    PhoneRuntime(Context context, Progress progress) {
        this.assets = context.getAssets();
        this.storage = context.getNoBackupFilesDir().toPath();
        this.libraries = context.getApplicationInfo().nativeLibraryDir;
        this.progress = progress;
    }

    private static String string(DataInputStream stream, int length) throws IOException {
        if (length < 1 || length > 4096) throw new IOException("Invalid runtime path");
        byte[] data = new byte[length];
        stream.readFully(data);
        return new String(data, StandardCharsets.UTF_8);
    }

    private static void link(String target, Path path) throws IOException {
        try {
            Os.symlink(target, path.toString());
        } catch (ErrnoException problem) {
            throw new IOException("Cannot install a runtime link", problem);
        }
    }

    private void transfer(InputStream input, Path path, long count, MessageDigest hash) throws IOException {
        try (OutputStream out = new BufferedOutputStream(Files.newOutputStream(path, StandardOpenOption.CREATE_NEW))) {
            while (count != 0) {
                if (Thread.currentThread().isInterrupted()) throw new IOException("Startup stopped");
                int n = input.read(buffer, 0, count < 0 ? buffer.length : (int)Math.min(buffer.length, count));
                if (n == -1) {
                    if (count > 0) throw new EOFException();
                    break;
                }
                out.write(buffer, 0, n);
                if (hash != null) hash.update(buffer, 0, n);
                if (count > 0) count -= n;
            }
        }
    }

    private void unpack(String name, Path root) throws IOException {
        // Defer symbolic links so no file is extracted through a link.
        List<String[]> links = new ArrayList<>();
        try (InputStream asset = assets.open(name, AssetManager.ACCESS_STREAMING);
             DataInputStream stream = new DataInputStream(new BufferedInputStream(
                     new GZIPInputStream(asset, 65536), 65536))) {
            for (int kind = stream.readUnsignedByte(); kind != 'E'; kind = stream.readUnsignedByte()) {
                int mode = stream.readInt();
                int length = stream.readInt();
                int size = stream.readInt();
                String relative = string(stream, length);
                Path path = root.resolve(relative).normalize();
                if (size < 0 || relative.startsWith("/") || !path.startsWith(root) || path.equals(root)) {
                    throw new IOException("Invalid runtime member");
                }
                if (kind == 'D') {
                    Files.createDirectories(path);
                } else if (kind == 'L') {
                    links.add(new String[]{relative, string(stream, size)});
                } else if (kind == 'F') {
                    Files.createDirectories(path.getParent());
                    transfer(stream, path, size, null);
                    if ((mode & 0111) != 0 && !path.toFile().setExecutable(true, true)) {
                        throw new IOException("Cannot set script permissions");
                    }
                } else {
                    throw new IOException("Unsupported runtime record");
                }
            }
            if (stream.read() != -1) throw new IOException("Unexpected runtime data");
        }
        for (String[] item : links) Files.createDirectories(root.resolve(item[0]).getParent());
        for (String[] item : links) link(item[1], root.resolve(item[0]));
    }

    static String hex(byte[] bytes) {
        StringBuilder value = new StringBuilder(bytes.length * 2);
        for (byte b : bytes) value.append(Character.forDigit((b >> 4) & 15, 16)).append(Character.forDigit(b & 15, 16));
        return value.toString();
    }

    private File model(String expected) throws IOException, NoSuchAlgorithmException {
        Path destination = storage.resolve("model-" + expected.substring(0, 16));
        if (!Files.isRegularFile(destination)) {
            progress.show("Installing the signed model on this phone…");
            Path folder = Files.createTempDirectory(storage, "model-install-");
            Path staged = folder.resolve("model.safetensors");
            MessageDigest hash = MessageDigest.getInstance("SHA-256");
            try (InputStream weights = assets.open("human-model.safetensors", AssetManager.ACCESS_STREAMING)) {
                transfer(weights, staged, -1, hash);
            }
            if (!expected.equals(hex(hash.digest()))) throw new IOException("Model checksum mismatch");
            Files.move(staged, destination, StandardCopyOption.ATOMIC_MOVE);
            Files.delete(folder);
        }
        return destination.toFile();
    }

    private static String revision(BufferedReader reader) throws IOException {
        String line = reader.readLine();
        if (line == null || !line.matches("[0-9a-f]{64}")) throw new IOException("Invalid runtime version");
        return line;
    }

    Process launch() throws IOException, NoSuchAlgorithmException {
        String cpu, project, weights;
        try (BufferedReader reader = new BufferedReader(new InputStreamReader(
                assets.open("human-engine.txt"), StandardCharsets.US_ASCII))) {
            cpu = revision(reader);
            project = revision(reader);
            weights = revision(reader);
        }
        File bundle = model(weights);
        Path root = storage.resolve("engine-" + cpu.substring(0, 16));
        if (!Files.isDirectory(root)) {
            progress.show("Preparing the phone’s CPU runtime…");
            Path staging = Files.createTempDirectory(storage, "engine-install-");
            unpack("human-runtime.gz", staging);
            Files.createDirectories(staging.resolve("native"));
            Files.createFile(staging.resolve("root/model-bundle/model.safetensors"));
            Files.move(staging, root, StandardCopyOption.ATOMIC_MOVE);
        }
        Path code = storage.resolve("project-" + project.substring(0, 16));
        if (!Files.isDirectory(code)) {
            progress.show("Installing the H.U.M.A.N workspace…");
            Path staging = Files.createTempDirectory(storage, "project-install-");
            unpack("human-project.gz", staging);
            Files.move(staging, code, StandardCopyOption.ATOMIC_MOVE);
        }
        Path saved = Files.createDirectories(storage.resolve("workspace"));
        Path temporary = Files.createTempDirectory(storage, "session-");
        link(libraries + "/libtalloc.so", temporary.resolve("libtalloc.so.2"));
        Path appRoot = code.resolve("root/human-project");
        Files.createDirectories(root.resolve("root/human-project"));
        List<String> command = new ArrayList<>(Arrays.asList(
            libraries + "/libProot.so", "-0", "--kill-on-exit", "--link2symlink", "--sysvipc",
            "-r", root.toString(), "-b", libraries + ":/native", "-b", "/dev", "-b", "/proc", "-b", "/sys",
            "-b", bundle + ":/root/model-bundle/model.safetensors", "-b", appRoot + ":/root/human-project",
            "-b", Files.createDirectories(saved.resolve("home")) + ":/home", "-w", "/root/human-project"));
        for (String folder : new String[]{"disease_runs", "runs", "outputs", "data_path"}) {
            Files.createDirectories(appRoot.resolve(folder));
            command.add("-b");
            command.add(Files.createDirectories(saved.resolve(folder)) + ":/root/human-project/" + folder);
        }
        command.addAll(Arrays.asList("/usr/bin/env", "-i", "HOME=/home", "TERM=dumb", "LANG=C.UTF-8",
            "PATH=/opt/human-venv/bin:/usr/local/bin:/usr/bin:/bin", "PYTHONDONTWRITEBYTECODE=1",
            "PYTHONPATH=/root/human-project/src:/opt/human-venv/lib/python3.12/site-packages",
            "/opt/human-venv/bin/python", "-u", "Cell/phone_cpu_engine.py",
            "--android-app", "--model-bundle", "/root/model-bundle", "--threads", "4"));
        ProcessBuilder builder = new ProcessBuilder(command).directory(temporary.toFile()).redirectErrorStream(true);
        builder.environment().put("LD_LIBRARY_PATH", temporary + ":" + libraries);
        builder.environment().put("PROOT_LOADER", libraries + "/libLoader.so");
        builder.environment().put("PROOT_TMP_DIR", temporary.toString());
        progress.show("Starting the local CPU engine…");
        return builder.start();
    }
}
