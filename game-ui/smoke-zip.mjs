// Tiny, in-memory ZIP fixtures for browser tests. No user files are opened.
import {createHash} from 'node:crypto';
import {crc32, deflateRawSync} from 'node:zlib';

export function fixtureChecksum(bytes, inventory, cover = '') {
  const digest = createHash('sha256').update(inventory + '\n' + cover + '\n');
  const block = 4 * 1024 * 1024;
  for (let at = 0; at < bytes.length; at += block) {
    digest.update(createHash('sha256').update(bytes.subarray(at, at + block)).digest());
  }
  return 'v1=' + digest.digest('hex');
}

export function fixtureZip(files, compress = false) {
  const body = [], directory = [];
  const offsets = new Map();
  let offset = 0;
  for (const [name, content] of Object.entries(files)) {
    const path = Buffer.from(name);
    const data = Buffer.from(content);
    const packed = compress ? deflateRawSync(data) : data;
    const header = Buffer.alloc(30);
    header.writeUInt32LE(0x04034b50);
    header.writeUInt16LE(20, 4);
    header.writeUInt16LE(0x800, 6);
    header.writeUInt16LE(compress ? 8 : 0, 8);
    header.writeUInt16LE(33, 12); // 1980-01-01
    header.writeUInt32LE(crc32(data), 14);
    header.writeUInt32LE(packed.length, 18);
    header.writeUInt32LE(data.length, 22);
    header.writeUInt16LE(path.length, 26);
    const entry = Buffer.alloc(46);
    entry.writeUInt32LE(0x02014b50);
    entry.writeUInt16LE(20, 4);
    header.copy(entry, 6, 4);
    entry.writeUInt32LE(offset, 42);
    body.push(header, path, packed);
    directory.push(entry, path);
    offsets.set(name, offset + header.length + path.length);
    offset += header.length + path.length + packed.length;
  }
  const index = Buffer.concat(directory);
  const footer = Buffer.alloc(22);
  footer.writeUInt32LE(0x06054b50);
  footer.writeUInt16LE(offsets.size, 8);
  footer.writeUInt16LE(offsets.size, 10);
  footer.writeUInt32LE(index.length, 12);
  footer.writeUInt32LE(offset, 16);
  return {bytes: Buffer.concat([...body, index, footer]), offsets};
}

// The server receipt counts every member once, including the manifest itself.
export function documentFixture() {
  return {
    'artifacts.csv': 'index', 'README.md': 'readme', 'Lab-Submission.xlsx': 'workbook',
    'Start-Here.html': 'guide', 'Submission-Note.txt': 'note', 'Handoff-Summary.pdf': 'summary',
    'Full-Run-Generation-Report.pdf': 'report', 'candidates.csv': 'index', 'molecular_components.csv': 'index',
    'evidence/evidence_status.csv': 'status', 'evidence/generation_metrics.csv': 'first',
    'evidence/evaluation_metrics.csv': 'second', 'evidence/experimental_records.csv': 'records',
  };
}
