import { defineConfig } from "vite";
export default defineConfig({
  publicDir: false,
  build: {
    outDir: "node_modules/.showcase",
    emptyOutDir: true,
    rollupOptions: { input: "showcase.html" },
  },
});
