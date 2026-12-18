import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";

export default defineConfig({
  plugins: [react()],
  server: {
    proxy: {
      "/api": "http://127.0.0.1:8000"
    }
  },
  build: {
    outDir: "../static",
    emptyOutDir: false,
    rollupOptions: {
      output: {
        entryFileNames: "app.js",
        chunkFileNames: "assets/[name].js",
        assetFileNames: (asset) =>
          asset.name && asset.name.endsWith(".css")
            ? "app.css"
            : "assets/[name][extname]"
      }
    }
  }
});
