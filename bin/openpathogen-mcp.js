#!/usr/bin/env node
import { startMcpServer } from '../node/mcp-server.js';

startMcpServer().catch((err) => {
  process.stderr.write(`Fatal MCP error: ${err && err.stack ? err.stack : String(err)}\n`);
  process.exit(1);
});
