const { createInterface } = require('node:readline');
const lines = createInterface({ input: process.stdin, crlfDelay: Infinity });
let held;

function respond(message) {
  process.stdout.write(JSON.stringify(message) + '\n');
}

lines.on('line', line => {
  const { id, command, payload, v } = JSON.parse(line);
  const packet = { id, v, ok: true, data: command === 'health' ? { status: 'ok' } : payload.input };
  switch (payload.input) {
    case 'reversed':
      held = packet;
      break;
    case 'second':
      respond(packet);
      respond(held);
      break;
    case 'bad input':
      respond({ id, v, ok: false, error: { code: 'INVALID', message: 'Choose a valid input.' } });
      break;
    case 'broken':
      process.stdout.write('{bad json\n');
      break;
    case 'invalid UTF8':
      process.stdout.write(Buffer.from([0xff, 0x0a]));
      break;
    case 'end':
      process.exit(1);
      break;
    case 'hang':
      break;
    default: {
      // Flush one byte of a Unicode code point before its remaining bytes.
      const bytes = Buffer.from(JSON.stringify(packet) + '\n');
      const position = bytes.indexOf(0xe2);
      if (position === -1) return respond(packet);
      process.stdout.write(bytes.subarray(0, position + 1));
      setTimeout(() => process.stdout.write(bytes.subarray(position + 1)), 10);
    }
  }
});
