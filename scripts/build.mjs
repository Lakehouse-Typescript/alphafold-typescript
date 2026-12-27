import { chmod, copyFile } from "node:fs/promises";
await copyFile("src/report.html", "dist/report.html");
await chmod("dist/cli.js", 0o755);
