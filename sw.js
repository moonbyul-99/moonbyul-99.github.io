/* ===========================================================
 * sw.js — retire the old (Hux) service worker.
 * The 2026 redesign no longer uses a service worker; this file
 * clears the old caches and unregisters itself on update.
 * ========================================================== */

self.addEventListener("install", function () {
  self.skipWaiting();
});

self.addEventListener("activate", function (event) {
  event.waitUntil(
    (async function () {
      try {
        var keys = await caches.keys();
        await Promise.all(
          keys.map(function (key) {
            return caches.delete(key);
          })
        );
        await self.registration.unregister();
        var clients = await self.clients.matchAll({ type: "window" });
        clients.forEach(function (client) {
          client.navigate(client.url);
        });
      } catch (error) {
        /* nothing to clean up */
      }
    })()
  );
});
