/**
 * Minimalistic, zero-dependency interactive SVG chart primitives.
 * Crisp hairlines, high legibility on white background, hover tooltips.
 */

export interface BarGroup {
  label: string;
  sublabel?: string;
  values: {
    key: string;
    name: string;
    value: number;
    sd?: number;
    color: string;
  }[];
}

export function renderGroupedBarChart(
  container: HTMLElement,
  groups: BarGroup[],
  options: {
    yLabel: string;
    height?: number;
    unit?: string;
    maxY?: number;
  }
): void {
  const width = 740;
  const height = options.height ?? 290;
  const pad = { top: 20, right: 16, bottom: 48, left: 52 };
  const plotW = width - pad.left - pad.right;
  const plotH = height - pad.top - pad.bottom;

  let maxVal = options.maxY ?? 0;
  for (const g of groups) {
    for (const v of g.values) {
      const top = v.value + (v.sd ?? 0);
      if (top > maxVal) maxVal = top;
    }
  }
  maxVal = Math.max(10, Math.ceil((maxVal * 1.12) / 10) * 10);

  const yScale = (v: number) => pad.top + plotH - (v / maxVal) * plotH;
  const nTicks = 4;
  const ticks: number[] = [];
  for (let i = 0; i <= nTicks; i++) ticks.push(Math.round((maxVal * i) / nTicks));

  const groupW = plotW / groups.length;
  const innerPad = Math.min(26, groupW * 0.16);
  const usableW = groupW - innerPad * 2;

  const svgParts: string[] = [];
  svgParts.push(`<svg class="chart-svg" viewBox="0 0 ${width} ${height}" role="img" aria-label="${escapeHtml(options.yLabel)}">`);

  // Horizontal gridlines + Y ticks
  for (const t of ticks) {
    const y = yScale(t);
    svgParts.push(
      `<line x1="${pad.left}" y1="${y}" x2="${width - pad.right}" y2="${y}" stroke="${t === 0 ? '#9ca3af' : '#f3f4f6'}" stroke-width="1" />`
    );
    svgParts.push(
      `<text x="${pad.left - 8}" y="${y + 4}" text-anchor="end" font-size="11" font-family="ui-monospace, monospace" fill="#6b7280">${t}</text>`
    );
  }

  // Y axis label
  svgParts.push(
    `<text x="14" y="${pad.top + plotH / 2}" text-anchor="middle" font-size="11" fill="#6b7280" transform="rotate(-90 14 ${pad.top + plotH / 2})">${escapeHtml(options.yLabel)}</text>`
  );

  // Bars
  groups.forEach((g, gi) => {
    const gx = pad.left + gi * groupW + innerPad;
    const nBars = g.values.length;
    const gap = 4;
    const barW = Math.max(8, (usableW - gap * (nBars - 1)) / nBars);

    g.values.forEach((v, vi) => {
      const bx = gx + vi * (barW + gap);
      const by = yScale(v.value);
      const bh = Math.max(1, yScale(0) - by);
      const tip = `${g.label} · ${v.name}: ${v.value.toFixed(1)}${v.sd ? ` ± ${v.sd.toFixed(1)}` : ''} ${options.unit ?? 'pts'}`;

      svgParts.push(
        `<rect class="bar-hit" x="${bx.toFixed(1)}" y="${by.toFixed(1)}" width="${barW.toFixed(1)}" height="${bh.toFixed(1)}" rx="2" fill="${v.color}" data-tip="${escapeAttr(tip)}" style="cursor:pointer" />`
      );

      // Value label on top if space permits
      if (barW >= 18) {
        svgParts.push(
          `<text x="${(bx + barW / 2).toFixed(1)}" y="${(by - 5).toFixed(1)}" text-anchor="middle" font-size="9.5" font-family="ui-monospace, monospace" fill="#374151">${v.value.toFixed(1)}</text>`
        );
      }

      // Optional SD whisker
      if (v.sd && v.sd > 0.2) {
        const yHi = yScale(v.value + v.sd);
        const yLo = yScale(Math.max(0, v.value - v.sd));
        const cx = bx + barW / 2;
        svgParts.push(
          `<line x1="${cx.toFixed(1)}" y1="${yHi.toFixed(1)}" x2="${cx.toFixed(1)}" y2="${yLo.toFixed(1)}" stroke="#111827" stroke-width="1" opacity="0.55" />`
        );
      }
    });

    const centerX = pad.left + gi * groupW + groupW / 2;
    svgParts.push(
      `<text x="${centerX.toFixed(1)}" y="${height - 22}" text-anchor="middle" font-size="12" font-weight="600" fill="#111827">${escapeHtml(g.label)}</text>`
    );
    if (g.sublabel) {
      svgParts.push(
        `<text x="${centerX.toFixed(1)}" y="${height - 7}" text-anchor="middle" font-size="10" font-family="ui-monospace, monospace" fill="#6b7280">${escapeHtml(g.sublabel)}</text>`
      );
    }
  });

  svgParts.push('</svg>');

  // Legend from first group
  const legendItems = (groups[0]?.values ?? [])
    .map(
      (v) =>
        `<span class="legend-item"><span class="legend-swatch" style="background:${v.color}"></span>${escapeHtml(v.name)}</span>`
    )
    .join('');

  container.innerHTML = `${svgParts.join('')}<div class="chart-legend">${legendItems}</div><div class="tooltip"></div>`;
  attachTooltipHandlers(container, '.bar-hit');
}

export interface ScatterSeries {
  name: string;
  color: string;
  points: { x: number; y: number; tip: string }[];
}

export function renderScatterChart(
  container: HTMLElement,
  series: ScatterSeries[],
  options: { xLabel: string; yLabel: string; minVal?: number; maxVal?: number; diagonal?: boolean }
): void {
  const width = 360;
  const height = 260;
  const pad = { top: 14, right: 16, bottom: 42, left: 46 };
  const plotW = width - pad.left - pad.right;
  const plotH = height - pad.top - pad.bottom;

  let minV = options.minVal ?? -2.5;
  let maxV = options.maxVal ?? 4.0;
  for (const s of series) {
    for (const p of s.points) {
      if (p.x < minV) minV = Math.floor(p.x);
      if (p.x > maxV) maxV = Math.ceil(p.x);
      if (p.y < minV) minV = Math.floor(p.y);
      if (p.y > maxV) maxV = Math.ceil(p.y);
    }
  }

  const xScale = (v: number) => pad.left + ((v - minV) / (maxV - minV)) * plotW;
  const yScale = (v: number) => pad.top + plotH - ((v - minV) / (maxV - minV)) * plotH;

  const parts: string[] = [`<svg class="chart-svg" viewBox="0 0 ${width} ${height}">`];

  const ticks = [-2, -1, 0, 1, 2, 3, 4].filter((t) => t >= minV && t <= maxV);
  for (const t of ticks) {
    const x = xScale(t);
    const y = yScale(t);
    parts.push(`<line x1="${pad.left}" y1="${y}" x2="${width - pad.right}" y2="${y}" stroke="#f3f4f6" />`);
    parts.push(`<line x1="${x}" y1="${pad.top}" x2="${x}" y2="${pad.top + plotH}" stroke="#f3f4f6" />`);
    parts.push(`<text x="${pad.left - 7}" y="${y + 3.5}" text-anchor="end" font-size="10" font-family="ui-monospace, monospace" fill="#6b7280">${t}</text>`);
    parts.push(`<text x="${x}" y="${pad.top + plotH + 15}" text-anchor="middle" font-size="10" font-family="ui-monospace, monospace" fill="#6b7280">${t}</text>`);
  }

  parts.push(`<rect x="${pad.left}" y="${pad.top}" width="${plotW}" height="${plotH}" fill="none" stroke="#e5e7eb" />`);

  if (options.diagonal) {
    parts.push(
      `<line x1="${xScale(minV)}" y1="${yScale(minV)}" x2="${xScale(maxV)}" y2="${yScale(maxV)}" stroke="#9ca3af" stroke-dasharray="4 3" stroke-width="1.2" />`
    );
  }

  for (const s of series) {
    for (const p of s.points) {
      parts.push(
        `<circle class="pt-hit" cx="${xScale(p.x).toFixed(1)}" cy="${yScale(p.y).toFixed(1)}" r="3.4" fill="${s.color}" opacity="0.82" data-tip="${escapeAttr(p.tip)}" style="cursor:pointer" />`
      );
    }
  }

  parts.push(
    `<text x="${pad.left + plotW / 2}" y="${height - 5}" text-anchor="middle" font-size="10.5" fill="#6b7280">${escapeHtml(options.xLabel)}</text>`
  );
  parts.push(
    `<text x="12" y="${pad.top + plotH / 2}" text-anchor="middle" font-size="10.5" fill="#6b7280" transform="rotate(-90 12 ${pad.top + plotH / 2})">${escapeHtml(options.yLabel)}</text>`
  );
  parts.push('</svg>');

  const legend = series
    .map((s) => `<span class="legend-item"><span class="legend-swatch" style="background:${s.color}"></span>${escapeHtml(s.name)}</span>`)
    .join('');

  container.innerHTML = `${parts.join('')}<div class="chart-legend">${legend}</div><div class="tooltip"></div>`;
  attachTooltipHandlers(container, '.pt-hit');
}

export interface LineSeries {
  name: string;
  color: string;
  points: { x: number; y: number; tip: string }[];
}

export function renderSignedErrorChart(
  container: HTMLElement,
  series: LineSeries[],
  options: { xLabel: string; yLabel: string }
): void {
  const width = 360;
  const height = 260;
  const pad = { top: 14, right: 16, bottom: 42, left: 48 };
  const plotW = width - pad.left - pad.right;
  const plotH = height - pad.top - pad.bottom;

  let minX = Infinity;
  let maxX = -Infinity;
  let minY = -40;
  let maxY = 40;
  for (const s of series) {
    for (const p of s.points) {
      if (p.x < minX) minX = p.x;
      if (p.x > maxX) maxX = p.x;
      if (p.y < minY) minY = p.y;
      if (p.y > maxY) maxY = p.y;
    }
  }
  minY = Math.floor((minY - 15) / 25) * 25;
  maxY = Math.ceil((maxY + 15) / 25) * 25;

  const xScale = (v: number) => pad.left + ((v - minX) / Math.max(1, maxX - minX)) * plotW;
  const yScale = (v: number) => pad.top + plotH - ((v - minY) / Math.max(1, maxY - minY)) * plotH;

  const parts: string[] = [`<svg class="chart-svg" viewBox="0 0 ${width} ${height}">`];

  // Y gridlines
  const step = maxY - minY > 180 ? 50 : 25;
  for (let t = Math.ceil(minY / step) * step; t <= maxY; t += step) {
    const y = yScale(t);
    parts.push(
      `<line x1="${pad.left}" y1="${y}" x2="${width - pad.right}" y2="${y}" stroke="${t === 0 ? '#6b7280' : '#f3f4f6'}" stroke-dasharray="${t === 0 ? '4 3' : ''}" />`
    );
    parts.push(`<text x="${pad.left - 7}" y="${y + 3.5}" text-anchor="end" font-size="10" font-family="ui-monospace, monospace" fill="#6b7280">${t > 0 ? `+${t}` : t}</text>`);
  }

  for (const xt of [400, 500, 600, 700, 800]) {
    if (xt >= minX - 20 && xt <= maxX + 20) {
      const x = xScale(xt);
      parts.push(`<text x="${x}" y="${pad.top + plotH + 15}" text-anchor="middle" font-size="10" font-family="ui-monospace, monospace" fill="#6b7280">${xt}</text>`);
    }
  }

  parts.push(`<rect x="${pad.left}" y="${pad.top}" width="${plotW}" height="${plotH}" fill="none" stroke="#e5e7eb" />`);

  for (const s of series) {
    const d = s.points
      .map((p, i) => `${i === 0 ? 'M' : 'L'}${xScale(p.x).toFixed(1)},${yScale(p.y).toFixed(1)}`)
      .join(' ');
    parts.push(`<path d="${d}" fill="none" stroke="${s.color}" stroke-width="2" />`);
    for (const p of s.points) {
      parts.push(
        `<circle class="line-hit" cx="${xScale(p.x).toFixed(1)}" cy="${yScale(p.y).toFixed(1)}" r="3.6" fill="${s.color}" data-tip="${escapeAttr(p.tip)}" style="cursor:pointer" />`
      );
    }
  }

  parts.push(
    `<text x="${pad.left + plotW / 2}" y="${height - 5}" text-anchor="middle" font-size="10.5" fill="#6b7280">${escapeHtml(options.xLabel)}</text>`
  );
  parts.push(
    `<text x="12" y="${pad.top + plotH / 2}" text-anchor="middle" font-size="10.5" fill="#6b7280" transform="rotate(-90 12 ${pad.top + plotH / 2})">${escapeHtml(options.yLabel)}</text>`
  );
  parts.push('</svg>');

  const legend = series
    .map((s) => `<span class="legend-item"><span class="legend-swatch" style="background:${s.color}"></span>${escapeHtml(s.name)}</span>`)
    .join('');

  container.innerHTML = `${parts.join('')}<div class="chart-legend">${legend}</div><div class="tooltip"></div>`;
  attachTooltipHandlers(container, '.line-hit');
}

function attachTooltipHandlers(container: HTMLElement, selector: string): void {
  const tip = container.querySelector<HTMLElement>('.tooltip');
  if (!tip) return;
  const targets = container.querySelectorAll<SVGElement>(selector);
  targets.forEach((el) => {
    el.addEventListener('mouseenter', () => {
      tip.textContent = el.getAttribute('data-tip') ?? '';
      tip.classList.add('visible');
    });
    el.addEventListener('mousemove', (ev) => {
      const rect = container.getBoundingClientRect();
      const x = Math.min(rect.width - 180, Math.max(8, ev.clientX - rect.left + 12));
      const y = Math.max(8, ev.clientY - rect.top - 34);
      tip.style.left = `${x}px`;
      tip.style.top = `${y}px`;
    });
    el.addEventListener('mouseleave', () => {
      tip.classList.remove('visible');
    });
  });
}

export function escapeHtml(s: string): string {
  return s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
}

function escapeAttr(s: string): string {
  return escapeHtml(s).replace(/"/g, '&quot;');
}
