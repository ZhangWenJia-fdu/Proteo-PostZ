(() => {
  const splits = document.querySelectorAll('.wb-split, .p4-layout');
  let timer;
  function refresh(only) {
    for (const split of only instanceof Element ? [only] : splits) {
      if (!split.clientWidth) continue;
      const page = split.closest('.wb-page');
      let stacked;
      if (page) {
        const height = innerHeight - page.getBoundingClientRect().top - 8;
        page.style.setProperty('--wb-height', height + 'px');
        stacked = split.clientWidth < 740 || split.clientWidth < .95 * height;
        split.classList.toggle('stacked', stacked);
      } else {
        stacked = innerWidth < (split.closest('.plot-workspace') ? 660 : 761);
        split.classList.toggle('vertical-panels', stacked);
      }
      const bar = split.querySelector('.wb-divider');
      bar.setAttribute('aria-orientation', stacked ? 'horizontal' : 'vertical');
      const pane = split.firstElementChild;
      bar.setAttribute('aria-valuenow', Math.round(100 * (stacked ?
        pane.offsetHeight / split.clientHeight : pane.offsetWidth / split.clientWidth)));
    }
  }
  function resized(only) {
    refresh(only);
    clearTimeout(timer);
    timer = setTimeout(() => {
      if ($.fn.dataTable) {
        $('.wb-page:visible table.dataTable:visible').each(function() {
          if ($.fn.dataTable.isDataTable(this)) $(this).DataTable().columns.adjust();
        });
      }
      $(window).trigger('resize');
    }, 140);
  }
  const observer = new ResizeObserver(refresh);
  observer.observe(document.querySelector('nav'));
  for (const split of splits) {
    observer.observe(split);
    const divider = split.querySelector('.wb-divider');
    const resetButton = split.querySelector('.wb-reset');
    function resize(value) {
      const stacked = divider.getAttribute('aria-orientation') === 'horizontal';
      resetButton.disabled = false;
      if (!stacked) split.classList.add('adjusted');
      split.style.setProperty(stacked ? '--down' : '--across', Math.max(10, Math.min(90, value)) + '%');
      resized(split);
    }
    let drag, frame;
    divider.onpointerdown = e => {
      if (e.button !== 0) return;
      const vertical = divider.getAttribute('aria-orientation') === 'horizontal';
      const pane = split.firstElementChild;
      drag = vertical ?
        { axis: 'clientY', start: pane.offsetHeight, size: split.clientHeight, origin: e.clientY } :
        { axis: 'clientX', start: pane.offsetWidth, size: split.clientWidth, origin: e.clientX };
      divider.setPointerCapture(e.pointerId);
    };
    divider.onpointermove = e => {
      if (!drag || !divider.hasPointerCapture(e.pointerId)) return;
      const { axis, start, size, origin } = drag;
      cancelAnimationFrame(frame);
      frame = requestAnimationFrame(() => resize(100 * (start + e[axis] - origin) / size));
    };
    divider.onkeydown = e => {
      if (!e.key.startsWith('Arrow')) return;
      e.preventDefault();
      resize(Number(divider.getAttribute('aria-valuenow')) + (/Left|Up/.test(e.key) ? -4 : 4));
    };
    const reset = () => {
      cancelAnimationFrame(frame);
      split.classList.remove('adjusted');
      resetButton.disabled = true;
      split.style.removeProperty('--across');
      split.style.removeProperty('--down');
      resized(split);
    };
    divider.ondblclick = reset;
    resetButton.onclick = reset;
    split.querySelectorAll('.wb-expand').forEach(button => {
      const target = button.closest('.wb-inventory, .p4-results') || split;
      const label = button.textContent;
      button.onclick = () => {
        const expanded = target.classList.toggle(target.matches('.p4-results') ? 'p4-expanded' : 'expanded');
        button.focus({ preventScroll: true });
        if (target.querySelector('#explorer_preview_ui'))
          Shiny.setInputValue('explorer_expanded', expanded);
        button.textContent = expanded ? 'Return to layout' : label;
        button.setAttribute('aria-expanded', expanded);
        resized(split);
      };
    });
  }
  document.addEventListener('keydown', e => {
    if (e.key === 'Escape' && !document.querySelector(':popover-open,.selectize-input.dropdown-active,.modal.show'))
      $('.wb-expand[aria-expanded=true]:visible').last().trigger('click');
  });
  window.addEventListener('resize', refresh);
  // Reuse the bound controls across tabs, including in an expanded result view.
  const tc = document.querySelector('.wb-timecourse');
  if (tc) {
    const settings = tc.querySelector('.wb-shared-settings');
    const actions = tc.querySelector('.wb-bar');
    const status = tc.querySelector('.wb-state');
    function placeExport() {
      const split = tc.querySelector('.tab-pane.active > .wb-split');
      if (!split) return;
      const results = split.querySelector('.wb-results');
      const left = split.querySelector('.wb-left');
      if (!left.contains(settings)) left.querySelector('.wb-inputs').append(settings);
      if (!results.contains(status)) results.append(status);
      const host = split.classList.contains('expanded') ? results : left;
      if (actions.parentElement !== host) host.append(actions);
    }
    placeExport();
    $(tc).on('shown.bs.tab', placeExport);
    tc.addEventListener('click', e => {
      if (e.target.closest('.wb-tools .wb-expand')) placeExport();
    });
  }
  $(document).on('shown.bs.tab', refresh);
  document.addEventListener('toggle', e => {
    if (e.target.matches('.wb-inputs details[open]')) {
      resized();
      if (e.target.matches('.wb-export,.wb-advanced'))
        e.target.scrollIntoView({ block: 'nearest' });
    }
  }, true);
  // Keep the original server-side data and escaped strings for searching and export.
  $(document).on('draw.dt', '.wb-page table', (event, settings) => {
    const api = new $.fn.dataTable.Api(settings);
    const info = api.page.info();
    const pager = api.table().container().querySelector('.dataTables_paginate');
    if (pager) pager.hidden = info.pages <= 1;
    api.columns().every(function() {
      const name = this.header().textContent.trim();
      this.nodes().toArray().forEach(cell => {
        if (/^(Action|Message)$/.test(name)) cell.classList.add('wb-prose');
        if (name === 'Keys') cell.classList.add('wb-keys');
        if (cell.childElementCount || cell.textContent.length < (name === 'Keys' ? 42 : 128)) return;
        const detail = document.createElement('details');
        const summary = document.createElement('summary');
        summary.textContent = cell.textContent.slice(0, 36) + '… View full';
        detail.append(summary, cell.textContent);
        cell.replaceChildren(detail);
      });
    });
  });
  refresh();
})();

// Keep drafts outside Shiny until an explicit Apply.
(() => {
  const editors = new WeakMap();
  function editor(root) {
    const grid = root.querySelector('.meta-grid');
    const note = root.querySelector('.meta-note');
    const controls = root.querySelector('fieldset');
    const ns = root.id.slice(0, -'editor'.length);
    let epoch, columns, rows, revision = 0, dirty = false;
    const values = () => rows.map(row => row.map(cell => cell.value));
    const all = root.querySelector('.meta-all');
    const batch = root.querySelector('.meta-batch');
    const field = key => document.getElementById(ns + key);
    let visible = [];
    function refreshFields() {
      if (!rows?.length) return;
      const stage = field('axis').value === 'stage';
      const repeated = field('design').value === 'repeated';
      const aggregate = field('aggregate').checked;
      const has = (key, test = v => v !== '') => {
        const j = columns.indexOf(key);
        return rows.some(row => test(row[j].value.trim()));
      };
      const inactive = stage ? ['Time','TimeUnit'] : ['Stage','StageOrder'];
      const excluded = has('Include', v => v.toLowerCase() === 'false');
      const required = new Set(['Include', ...(stage ? ['Stage','StageOrder'] : ['Time','TimeUnit'])]);
      if (!field('single').value.trim() || has('Condition')) required.add('Condition');
      if (repeated) required.add('Subject');
      if (field('batch').checked && has('Batch')) required.add('Batch');
      const basic = new Set([...required, 'SampleID','Condition','BiologicalReplicate']);
      if (batch.checked || has('Batch')) basic.add('Batch');
      if (aggregate) ['ObservationID','RunID','TechnicalReplicate'].forEach(k => basic.add(k));
      if (excluded) basic.add('ExclusionReason');
      const headers = grid.querySelectorAll('th');
      visible = [];
      columns.forEach((key,j) => {
        const th = headers[j];
        let label = required.has(key) ? 'Required' : 'Optional';
        if (inactive.includes(key)) label = 'Inactive';
        if (!j) label = 'Locked';
        if (key === 'BiologicalReplicate') label = 'Recommended';
        if (key === 'Fraction') label = 'Leave blank';
        if (key === 'ExclusionReason' && excluded) label = 'If excluded';
        if (key === 'ObservationID' && (aggregate || has('TechnicalReplicate'))) label = 'For shared runs';
        if (aggregate && ['RunID','TechnicalReplicate'].includes(key)) label = 'One of two';
        if (th.dataset.role !== label) {
          th.dataset.role = label;
          th.setAttribute('aria-label', key + ' · ' + label);
        }
        const show = all.checked || basic.has(key) || (!inactive.includes(key) && has(key));
        if (show) visible.push(j);
        if (th.hidden === show) {
          th.hidden = !show;
          rows.forEach(row => { row[j].parentNode.hidden = !show; });
        }
      });
      batch.disabled = all.checked || has('Batch');
      batch.checked = batch.checked || has('Batch');
      const help = [];
      if (!all.checked && inactive.some(k => has(k))) help.push('Inactive axis values are retained. Use Show all fields to review them.');
      if (aggregate) help.push('Shared runs need one ObservationID per observation and distinct RunID or TechnicalReplicate values.');
      if (excluded) help.push('Give a reason for each excluded sample.');
      if (all.checked || has('Fraction')) help.push('Fraction-level input is unsupported. Integrate fractions upstream.');
      root.querySelector('.meta-help').textContent = help.join(' ');
    }
    all.onchange = batch.onchange = refreshFields;
    ['axis','design','aggregate','batch','single'].forEach(key => $(field(key)).on('change', refreshFields));
    field('single').addEventListener('input', refreshFields);
    function changed() {
      refreshFields();
      revision++;
      if (!dirty) Shiny.setInputValue(ns+'metadata_dirty', true, {priority:'event'});
      dirty = true;
      note.textContent = 'Unapplied edits · click Apply metadata before running analysis.';
    }
    grid.oninput = changed;
    root.addEventListener('click', e => {
      if (e.target.closest('a') && controls.disabled) e.preventDefault();
      if (e.target.id === ns+'remap' && dirty && !confirm('Replace unapplied edits with mapped metadata?')) {
        e.preventDefault();
        e.stopPropagation();
      }
    }, true);
    grid.onpaste = event => {
      const cell = event.target;
      if (!cell.matches('input')) return;
      event.preventDefault();
      const lines = event.clipboardData.getData('text/plain').replace(/\r\n?/g, '\n').replace(/\n$/, '').split('\n');
      const block = lines.map(line => line.split('\t'));
      if (block.some(line => line.some(v => v.startsWith('"') && !v.endsWith('"')))) {
        note.textContent = 'Paste rejected. Use CSV import for quoted multiline cells.';
        return;
      }
      const r = cell.closest('tr').sectionRowIndex, c = visible.indexOf(cell.parentNode.cellIndex);
      // A full template pasted from SampleID always follows the canonical schema.
      const target = c === 0 && block[0].length === columns.length ? columns.map((_,j) => j) : visible;
      if (c < 0 || r + block.length > rows.length || block.some(line => line.length !== block[0].length ||
          c + line.length > target.length) || (!c && block.some((line,i) => line[0] !== rows[r+i][0].value))) {
        note.textContent = 'Paste rejected. Check dimensions and SampleID order. No cells changed.';
        return;
      }
      block.forEach((line,i) => line.forEach((v,j) => { rows[r+i][target[c+j]].value = v; }));
      changed();
    };
    grid.onkeydown = e => {
      if (e.key === 'Enter') {
        e.preventDefault();
        const cell = e.target.parentNode;
        rows[cell.parentNode.sectionRowIndex + (e.shiftKey ? -1 : 1)]?.[cell.cellIndex].focus();
      }
    };
    root.querySelector('.meta-edit').onclick = () => {
      rows[0][document.getElementById(ns+'axis').value === 'stage' ? 3 : 1].focus();
    };
    root.querySelector('.meta-import').onclick = () => {
      if (!dirty || confirm('Replace unapplied edits with imported metadata?')) root.querySelector('input[type=file]').click();
    };
    root.querySelector('.meta-apply').onclick = () => {
      const data = Object.fromEntries(columns.map((k,j) => [k, rows.map(row => row[j].value)]));
      Shiny.setInputValue(ns+'commit_metadata', {epoch, revision, values:data}, {priority:'event'});
    };
    root.querySelector('.meta-save').onclick = () => {
      const csv = [columns,...values()].map(row => row.map(v => '"' + v.replaceAll('"','""') + '"').join(',')).join('\r\n');
      const a = document.createElement('a');
      a.href = URL.createObjectURL(new Blob(['\uFEFF',csv,'\r\n'], {type:'text/csv;charset=utf-8'}));
      a.download = 'study-metadata.csv';
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 30000);
    };
    return msg => {
      if (msg.ack != null) {
        if (revision === msg.ack) {
          document.getElementById(ns+'design_view').selectize?.enable();
          dirty = false;
          Shiny.setInputValue(ns+'metadata_dirty', false, {priority:'event'});
          note.textContent = 'Applied · check preflight below.';
        }
        return;
      }
      controls.inert = controls.disabled = !!msg.reset;
      if (msg.reset || epoch !== msg.epoch) {
        field('design_view').selectize?.disable();
        all.checked = false;
      }
      batch.checked = false;
      grid.replaceChildren();
      revision++;
      dirty = false;
      Shiny.setInputValue(ns+'metadata_dirty', false, {priority:'event'});
      rows = [];
      if (msg.reset) return;
      epoch = msg.epoch;
      columns = msg.columns;
      const table = document.createElement('table');
      const head = table.createTHead().insertRow();
      columns.forEach(k => {
        const th = document.createElement('th');
        th.textContent = k;
        head.append(th);
      });
      const body = table.createTBody();
      msg.rows[0].forEach((id,i) => {
        const tr = body.insertRow();
        rows.push(columns.map((k,j) => {
          const input = document.createElement('input');
          input.readOnly = j === 0;
          input.value = msg.rows[j][i];
          input.title = j ? k + ' · ' + id : id;
          input.setAttribute('aria-label', input.title);
          tr.insertCell().append(input);
          return input;
        }));
      });
      grid.append(table);
      refreshFields();
      grid.scrollTo(0,0);
      note.textContent = rows.length + ' samples · draft only. Paste in matrix order.';
    };
  }
  Shiny.addCustomMessageHandler('ddaIdentification', msg => {
    ['run_venn', 'run_upset', 'run_phys'].forEach(id => {
      const button = document.getElementById(id);
      if (button) {
        button.disabled = msg.disabled;
        button.title = msg.disabled ? 'Identification data unavailable in quantification-only mode.' : '';
      }
    });
  });
  Shiny.addCustomMessageHandler('tcMetadata', msg => {
    const root = document.getElementById(msg.id);
    if (!editors.has(root)) editors.set(root, editor(root));
    editors.get(root)(msg);
  });
})();

// Keep the exact numeric input intact while abbreviating the default at rest.
document.querySelectorAll('.pattern-amplitude input').forEach(input => {
  const refresh = () => input.closest('.pattern-amplitude').classList.toggle('at-default',
    input.value === input.defaultValue);
  input.addEventListener('input', refresh);
  input.addEventListener('change', refresh);
  refresh();
});
document.querySelectorAll('.pattern-picker').forEach(picker => {
  const boxes = Array.from(picker.querySelectorAll('input[type=checkbox]'));
  const total = picker.querySelector('.pattern-total');
  function refresh() {
    const checked = boxes.filter(box => box.checked);
    total.textContent = checked.length === boxes.length ? 'All patterns' :
      checked.length === 1 ? checked[0].value : checked.length + ' of ' + boxes.length + ' selected';
  }
  picker.addEventListener('change', refresh);
  picker.querySelectorAll('.pattern-actions button').forEach((button,i) => {
    button.onclick = () => {
      boxes.forEach(box => { box.checked = i === 0; });
      boxes[0].dispatchEvent(new Event('change', { bubbles:true }));
    };
  });
  refresh();
});

// Keep the short plot forms and Page 4 mounted when switching tabs.
document.querySelectorAll('.p4-workspace, .plot-workspace').forEach(page => {
  function fitPage() {
    if (!page.clientWidth) return;
    const height = Math.floor(innerHeight - page.getBoundingClientRect().top - 12);
    page.style.setProperty('--p4-height', height + 'px');
  }
  const observer = new ResizeObserver(fitPage);
  observer.observe(page);
  observer.observe(document.querySelector('nav'));
  window.addEventListener('resize', fitPage);
  $(document).on('shown.bs.tab', fitPage);

});

(() => {
  const page = document.querySelector('.p4-workspace');
  if (!page) return;
  const total = page.querySelector('.p4-total');
  const weights = [...total.closest('.p4-fields').querySelectorAll('input[type=number]')];
  function sumWeights() {
    const sum = weights.reduce((s, input) => s + input.valueAsNumber, 0);
    const warn = !Number.isFinite(sum) || Math.abs(sum - 1) > 1e-9;
    total.classList.toggle('warn', warn);
    total.textContent = 'Total weight: ' + (Number.isFinite(sum) ? sum.toFixed(2) : '—') +
      (warn ? ' · Recommended total is 1.00' : '');
  }
  weights.forEach(input => {
    input.addEventListener('input', sumWeights);
    $(input).on('change', sumWeights);
  });
  sumWeights();
})();
