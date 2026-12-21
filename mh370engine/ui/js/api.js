// Thin REST/WebSocket client for the local server (docs/engine/UI.md lists the endpoints).
export async function api(path, opts = {}) {
  const r = await fetch(path, { headers: opts.body && !(opts.body instanceof FormData) ? { 'Content-Type': 'application/json' } : {}, ...opts });
  const ct = r.headers.get('content-type') || '';
  const body = ct.includes('json') ? await r.json() : await r.text();
  if (!r.ok) {
    const msg = (body && body.detail) ? (typeof body.detail === 'string' ? body.detail : JSON.stringify(body.detail)) : r.statusText;
    const e = new Error(msg); e.status = r.status; throw e;
  }
  return body;
}
export const post = (p, data) => api(p, { method: 'POST', body: JSON.stringify(data ?? {}) });
export const put = (p, data) => api(p, { method: 'PUT', body: JSON.stringify(data ?? {}) });

export function liveSocket(onMsg, onState) {
  let ws, runId = null, closed = false, delay = 1000;
  const open = () => {
    const proto = location.protocol === 'https:' ? 'wss' : 'ws';
    ws = new WebSocket(`${proto}://${location.host}/ws/live${runId ? `?run_id=${encodeURIComponent(runId)}` : ''}`);
    ws.onopen = () => { delay = 1000; onState && onState('open'); };
    ws.onmessage = (ev) => { try { onMsg(JSON.parse(ev.data)); } catch (e) { console.warn(e); } };
    ws.onclose = () => { onState && onState('closed'); if (!closed) setTimeout(open, delay = Math.min(delay * 2, 15000)); };
  };
  open();
  return {
    subscribe(id) { runId = id || null; if (ws && ws.readyState === 1) ws.send(JSON.stringify({ run_id: runId })); },
    close() { closed = true; ws && ws.close(); },
  };
}

// time helpers: engine time = seconds since 2014-03-07T00:00:00Z
export function fmtT(t, secs = true) {
  if (t == null || !isFinite(t)) return '--:--';
  const d = Math.floor(t / 86400), s = ((t % 86400) + 86400) % 86400;
  const hh = String(Math.floor(s / 3600)).padStart(2, '0'), mm = String(Math.floor(s % 3600 / 60)).padStart(2, '0');
  const ss = String(Math.floor(s % 60)).padStart(2, '0');
  return `${d ? (7 + d) + 'Mar ' : ''}${hh}:${mm}${secs ? ':' + ss : ''}`;
}
export const esc = (s) => String(s ?? '').replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
export function toast(msg, err = false, ms = 3500) {
  const t = document.getElementById('toast');
  t.textContent = msg; t.className = 'toast' + (err ? ' err' : ''); t.hidden = false;
  clearTimeout(toast._h); toast._h = setTimeout(() => (t.hidden = true), ms);
}
