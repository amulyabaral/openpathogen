/* copy-code.js — CSP-safe copy buttons for documentation code blocks. */
'use strict';

document.querySelectorAll('[data-copy]').forEach((btn) => {
  btn.addEventListener('click', async () => {
    const code = btn.closest('.doc-pre')?.querySelector('pre code')?.textContent;
    if (!code) return;
    let ok = false;
    try {
      if (navigator.clipboard?.writeText) {
        await navigator.clipboard.writeText(code);
        ok = true;
      }
    } catch (_) {}
    if (!ok) {
      const ta = document.createElement('textarea');
      ta.value = code;
      ta.setAttribute('readonly', '');
      ta.style.position = 'fixed';
      ta.style.opacity = '0';
      document.body.appendChild(ta);
      ta.select();
      try { ok = document.execCommand('copy'); } catch (_) {}
      ta.remove();
    }
    const prev = btn.textContent;
    btn.textContent = ok ? 'Copied ✓' : 'Select & copy';
    clearTimeout(btn._t);
    btn._t = setTimeout(() => { btn.textContent = prev; }, 1800);
  });
});
