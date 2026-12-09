"""DEPICT desktop app (Tkinter). Paste or load a SNP list (hg19 or GRCh38), check it, run DEPICT on GRCh38, follow the
progress with an estimated time remaining, and see the tissue multiplot and the top results.
Start with DEPICT_desktop.bat in the project folder (or: pythonw app/DEPICT_desktop.pyw).
"""
import os, queue, sys, threading, time, traceback
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

from . import engine as E

EXAMPLE = os.path.join(E.ROOT, "app", "example", "example_snps_hg19.txt")


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("DEPICT (GRCh38, 1000 Genomes 30x EUR-503)")
        self.geometry("1360x900"); self.minsize(1000, 700)
        self.q = queue.Queue(); self.run = None; self.prepared = None; self.loaded_file = None; self.img = None
        self._build()
        self.after(200, self._pump)
        self.protocol("WM_DELETE_WINDOW", self._close)

    def report_callback_exception(self, exc, val, tb):
        # Tk swallows errors in button/timer callbacks (and pythonw has no console): log them and show them
        msg = "".join(traceback.format_exception(exc, val, tb))
        print(f"[{time.strftime('%H:%M:%S')}] error in the window:\n{msg}", file=sys.stderr, flush=True)
        log = os.environ.get("DEPICT_APP_ERROR_LOG", "")
        try:
            self._busy(False)
        except Exception:
            pass
        messagebox.showerror("DEPICT desktop: error", msg[-2500:] + (f"\n\nAlso written to {log}" if log else ""))

    # ------------------------------------------------------------------ layout
    def _build(self):
        pad = dict(padx=6, pady=3)
        top = ttk.Frame(self); top.pack(fill="x", **pad)

        inp = ttk.LabelFrame(top, text="1. SNPs: chromosome, position, P value (hg19 or GRCh38; detected automatically)")
        inp.pack(side="left", fill="both", expand=True, padx=(0, 6))
        self.text = tk.Text(inp, height=12, width=60, font=("Consolas", 9), undo=True)
        sb = ttk.Scrollbar(inp, command=self.text.yview); self.text.configure(yscrollcommand=sb.set)
        self.text.pack(side="left", fill="both", expand=True); sb.pack(side="left", fill="y")
        bf = ttk.Frame(inp); bf.pack(side="left", fill="y", padx=4)
        ttk.Button(bf, text="Load file...", command=self._load_file).pack(fill="x", pady=2)
        ttk.Button(bf, text="Load example", command=self._load_example).pack(fill="x", pady=2)
        ttk.Button(bf, text="Clear", command=self._clear).pack(fill="x", pady=2)
        self.file_lbl = ttk.Label(bf, text="", wraplength=140, foreground="#555"); self.file_lbl.pack(fill="x", pady=6)

        opt = ttk.LabelFrame(top, text="2. Settings"); opt.pack(side="left", fill="y")
        self.v_label = tk.StringVar(value="my_analysis")
        self.v_out = tk.StringVar(value=E.settings()["output_root"])
        self.v_cut = tk.StringVar(value="5e-8"); self.v_gs = tk.StringVar(value="full")
        self.v_null = tk.StringVar(value="eur"); self.v_maf = tk.StringVar(value="0.01"); self.v_thr = tk.IntVar(value=12)
        r = 0
        def row(lbl, w):
            nonlocal r
            ttk.Label(opt, text=lbl).grid(row=r, column=0, sticky="w", **pad); w.grid(row=r, column=1, sticky="we", **pad); r += 1
        row("Analysis name", ttk.Entry(opt, textvariable=self.v_label, width=34))
        of = ttk.Frame(opt); ttk.Entry(of, textvariable=self.v_out, width=27).pack(side="left", fill="x", expand=True)
        ttk.Button(of, text="...", width=3, command=self._browse_out).pack(side="left")
        row("Results folder", of)
        row("P value cutoff", ttk.Combobox(opt, textvariable=self.v_cut, values=["5e-8", "1e-6", "1e-5"], width=12))
        gf = ttk.Frame(opt)
        ttk.Radiobutton(gf, text="Full (10,968 sets)", value="full", variable=self.v_gs).pack(anchor="w")
        ttk.Radiobutton(gf, text="Example (4 sets, quick test)", value="example", variable=self.v_gs).pack(anchor="w")
        row("Gene sets", gf)
        nf = ttk.Frame(opt)
        ttk.Radiobutton(nf, text="EUR-503 (any cutoff)", value="eur", variable=self.v_null).pack(anchor="w")
        ttk.Radiobutton(nf, text="DGI (original; strict cutoffs)", value="dgi", variable=self.v_null).pack(anchor="w")
        row("Null GWAS", nf)
        row("MAF set", ttk.Combobox(opt, textvariable=self.v_maf, values=["0.01", "0.001", "0.0001"], state="readonly", width=12))
        row("Java threads", ttk.Spinbox(opt, from_=1, to=20, textvariable=self.v_thr, width=6))
        self.v_seed = tk.StringVar(value="1")
        sf = ttk.Frame(opt); ttk.Entry(sf, textvariable=self.v_seed, width=8).pack(side="left")
        ttk.Label(sf, text="same seed = same results; empty = new draw each run", foreground="#555").pack(side="left", padx=4)
        row("Random seed", sf)
        self.v_perms = tk.StringVar(value="500"); self.v_reps = tk.StringVar(value="50")
        pf2 = ttk.Frame(opt)
        ttk.Combobox(pf2, textvariable=self.v_perms, values=["500", "2000", "5000", "10000"], width=7).pack(side="left")
        ttk.Label(pf2, text=" FDR reps").pack(side="left")
        ttk.Combobox(pf2, textvariable=self.v_reps, values=["50", "200", "500"], width=5).pack(side="left")
        ttk.Label(pf2, text="defaults 500 / 50; more = less seed noise, slower", foreground="#555").pack(side="left", padx=4)
        row("Permutations", pf2)
        opt.columnconfigure(1, weight=1)

        act = ttk.Frame(self); act.pack(fill="x", **pad)
        self.b_check = ttk.Button(act, text="Check input", command=self._check); self.b_check.pack(side="left")
        self.b_run = ttk.Button(act, text="Run DEPICT", command=self._start_run); self.b_run.pack(side="left", padx=6)
        self.b_cancel = ttk.Button(act, text="Cancel", command=self._cancel, state="disabled"); self.b_cancel.pack(side="left")
        ttk.Button(act, text="Open results folder", command=self._open_out).pack(side="left", padx=6)
        self.check_lbl = ttk.Label(act, text="", foreground="#333"); self.check_lbl.pack(side="left", padx=10)

        st = ttk.LabelFrame(self, text="3. Progress"); st.pack(fill="x", **pad)
        self.pbar = ttk.Progressbar(st, maximum=1000, mode="determinate"); self.pbar.pack(fill="x", padx=6, pady=(4, 2))
        sl = ttk.Frame(st); sl.pack(fill="x", padx=6)
        self.stage_lbl = ttk.Label(sl, text="Idle", font=("Segoe UI", 10, "bold")); self.stage_lbl.pack(side="left")
        self.eta_lbl = ttk.Label(sl, text="", font=("Segoe UI", 10)); self.eta_lbl.pack(side="right")
        self.steps_lbl = ttk.Label(st, text="", foreground="#555"); self.steps_lbl.pack(fill="x", padx=6, pady=(0, 4))

        self.nb = ttk.Notebook(self); self.nb.pack(fill="both", expand=True, **pad)
        self.t_check = self._textpage("Input check")
        pf = ttk.Frame(self.nb); self.nb.add(pf, text="Tissue plot")
        self.canvas = tk.Canvas(pf, background="white", highlightthickness=0)
        hs = ttk.Scrollbar(pf, orient="horizontal", command=self.canvas.xview)
        vs = ttk.Scrollbar(pf, orient="vertical", command=self.canvas.yview)
        self.canvas.configure(xscrollcommand=hs.set, yscrollcommand=vs.set)
        vs.pack(side="right", fill="y"); hs.pack(side="bottom", fill="x"); self.canvas.pack(fill="both", expand=True)
        self.tables = {}
        for key, title in (("tissues", "Top tissues"), ("genesets", "Top gene sets"), ("genes", "Top genes")):
            f = ttk.Frame(self.nb); self.nb.add(f, text=title)
            tv = ttk.Treeview(f, show="headings"); sb2 = ttk.Scrollbar(f, command=tv.yview); tv.configure(yscrollcommand=sb2.set)
            sb2.pack(side="right", fill="y"); tv.pack(fill="both", expand=True); self.tables[key] = tv
        self.t_log = self._textpage("Log")

    def _textpage(self, title):
        f = ttk.Frame(self.nb); self.nb.add(f, text=title)
        t = tk.Text(f, font=("Consolas", 9), wrap="word"); sb = ttk.Scrollbar(f, command=t.yview); t.configure(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y"); t.pack(fill="both", expand=True)
        return t

    def _set_text(self, w, s):
        w.configure(state="normal"); w.delete("1.0", "end"); w.insert("1.0", s); w.configure(state="disabled")

    # ------------------------------------------------------------------ input
    def _load_file(self):
        p = filedialog.askopenfilename(title="SNP list or summary statistics",
                                       filetypes=[("Text / gzip", "*.txt *.tsv *.csv *.gz *.tab"), ("All files", "*.*")])
        if not p:
            return
        self.prepared = None
        if os.path.getsize(p) <= 2e6 and not p.endswith(".gz"):
            self.loaded_file = None; self.text.delete("1.0", "end"); self.text.insert("1.0", open(p, errors="replace").read())
            self.file_lbl.configure(text="")
        else:                       # too large to show: read from disk when checking
            self.loaded_file = p; self.text.delete("1.0", "end")
            self.text.insert("1.0", f"# large file, read from disk:\n# {p}\n# {os.path.getsize(p)/1e6:.0f} MB")
            self.file_lbl.configure(text=os.path.basename(p))
        base = os.path.splitext(os.path.basename(p).replace(".gz", ""))[0]
        self.v_label.set("".join(c if c.isalnum() or c in "_-." else "_" for c in base)[:60])

    def _load_example(self):
        self.loaded_file = None; self.prepared = None; self.file_lbl.configure(text="")
        self.text.delete("1.0", "end"); self.text.insert("1.0", open(EXAMPLE).read()); self.v_label.set("example_hg19")

    def _clear(self):
        self.loaded_file = None; self.prepared = None; self.text.delete("1.0", "end"); self.file_lbl.configure(text="")

    def _browse_out(self):
        p = filedialog.askdirectory(initialdir=self.v_out.get() or E.ROOT)
        if p:
            self.v_out.set(p)

    def _read_options(self):
        o = E.Options(label=self.v_label.get().strip(), out_dir=os.path.join(self.v_out.get().strip(), self.v_label.get().strip()),
                      cutoff=self.v_cut.get().strip(), genesets=self.v_gs.get(), nulls=self.v_null.get(),
                      maf=self.v_maf.get(), threads=int(self.v_thr.get()), seed=self.v_seed.get().strip(),
                      perms=int(self.v_perms.get().replace(",", "").strip()), reps=int(self.v_reps.get().replace(",", "").strip()))
        E.check_options(o)
        return o

    # ------------------------------------------------------------------ check (in a worker thread)
    def _check(self, then_run=False):
        try:
            o = self._read_options()
        except (E.InputError, ValueError) as e:
            messagebox.showerror("Settings", str(e)); return
        text = self.text.get("1.0", "end"); path = self.loaded_file
        self._busy(True); self.check_lbl.configure(text="Reading the SNPs and detecting the build...")

        def work():
            try:
                t = E.parse_file(path) if path else E.parse_snps(text)
                call = E.detect_build(t)
                self.q.put(("checked", (t, call, o, then_run)))
            except E.InputError as e:
                self.q.put(("error", ("Input", str(e))))
            except Exception:
                self.q.put(("error", ("Input", traceback.format_exc())))
        threading.Thread(target=work, daemon=True).start()

    def _after_detect(self, t, call, o, then_run):
        build = call.build
        if build is None:
            msg = (call.note + "\n\nIs this list in hg19 (GRCh37) coordinates?\nYes = hg19 (will be lifted to GRCh38), No = GRCh38")
            if call.hint:
                msg += f"\n\n(The position column name suggests {call.hint}.)"
            ans = messagebox.askyesnocancel("Genome build", msg)
            if ans is None:
                self._busy(False); self.check_lbl.configure(text="Cancelled."); return
            build = "hg19" if ans else "hg38"
            call.note += f" Chosen by you: {build}."

        def work():
            try:
                p = E.prepare(t, build, o); p.call = call
                self.q.put(("prepared", (p, o, then_run)))
            except E.InputError as e:
                self.q.put(("error", ("Input", str(e))))
            except Exception:
                self.q.put(("error", ("Input", traceback.format_exc())))
        threading.Thread(target=work, daemon=True).start()

    def _after_prepare(self, p, o, then_run):
        self._busy(False); self.prepared = (p, o)
        bname = {"hg19": "hg19 (GRCh37)", "hg38": "GRCh38"}[p.build_used]
        rep = f"Genome build: {bname}. {p.call.note}\n\n{p.report}\n"
        if p.n_sig == 0:
            rep += f"\nNo SNP reaches P <= {o.cutoff}: DEPICT would find no loci."
        elif p.n_sig < 10:
            rep += f"\nOnly {p.n_sig} SNPs reach the cutoff: DEPICT needs several loci to say anything."
        self._set_text(self.t_check, rep); self.nb.select(0)
        self.check_lbl.configure(text=f"{bname}; {len(p.hg38):,} SNPs on GRCh38, {p.n_sig:,} at P <= {o.cutoff}")
        if then_run and p.n_sig > 0:
            self._launch(p, o)

    # ------------------------------------------------------------------ run
    def _start_run(self):
        if self.run and not self.run.done:
            return
        self._check(then_run=True)

    def _launch(self, p, o):
        if os.path.exists(os.path.join(o.out_dir, f"{o.label}_tissueenrichment.txt")):
            if not messagebox.askyesno("Results exist", f"{o.out_dir} already has results for '{o.label}'. Replace them?"):
                return
        need = E.heap_mb(o) / 1024 + 3          # Java heap + PLINK2 / Python
        free = E.free_memory_gb()
        if free is not None and free < need:
            if not messagebox.askyesno("Low memory", f"Only {free:.1f} GB of memory is free; this run needs about {need:.0f} GB "
                                       "(is another DEPICT run going on this computer, perhaps by another user?).\n\n"
                                       "Start anyway? It may fail or slow the computer down."):
                return
        try:
            self.run = E.Run(p, o)
        except Exception as e:
            messagebox.showerror("Could not start DEPICT", str(e)); return
        for tv in self.tables.values():
            tv.delete(*tv.get_children())
        self.canvas.delete("all"); self.img = None
        self.b_run.configure(state="disabled"); self.b_check.configure(state="disabled"); self.b_cancel.configure(state="normal")
        self.after(1000, self._tick)

    def _tick(self):
        if not self.run:
            return
        try:
            s = self.run.poll()
        except Exception:
            s = {"done": True, "error": traceback.format_exc(), "overall": 0, "stage": "", "stage_frac": 0, "eta": None,
                 "elapsed": 0, "stages": []}
            self.run.done = True; self.run.error = s["error"]
        self.pbar["value"] = int(1000 * s["overall"])
        extra = f"  ({s['nloci']} loci, {s['genes']} genes)" if s.get("nloci") is not None else ""
        if s["stage"] and not s["done"]:
            self.stage_lbl.configure(text=f"{s['stage']}: {100*s['stage_frac']:.0f}%{extra}")
        self.eta_lbl.configure(text=f"Elapsed {E.fmt_time(s['elapsed'])}" +
                               (f"   |   About {E.fmt_time(s['eta'])} remaining" if s["eta"] is not None else ""))
        mark = {"done": "[done]", "running": "[running]", "pending": "[ ]", "skipped": "[exists, reused]"}
        self.steps_lbl.configure(text="    ".join(f"{t} {mark[st]}" for t, st, _ in s["stages"]))
        self._set_text(self.t_log, E.tail(self.run.log, 200))
        if s["done"]:
            self.b_run.configure(state="normal"); self.b_check.configure(state="normal"); self.b_cancel.configure(state="disabled")
            if s["error"]:
                self.stage_lbl.configure(text="Stopped" if self.run.cancelled else "Failed")
                if not self.run.cancelled:
                    messagebox.showerror("DEPICT", s["error"][-3000:])
            else:
                self.stage_lbl.configure(text=f"Finished{extra}")
                self.pbar["value"] = 1000
                self._show_results()
            return
        self.after(1000, self._tick)

    def _show_results(self):
        o = self.run.o
        res = E.load_results(o.out_dir, o.label)
        for key, d in res.items():
            tv = self.tables[key]; tv.delete(*tv.get_children())
            tv["columns"] = list(d.columns)
            for c in d.columns:
                tv.heading(c, text=c); tv.column(c, width=420 if "description" in c.lower() or c == "Locus" else 150, stretch=True)
            for row in d.itertuples(index=False):
                tv.insert("", "end", values=list(row))
        png = os.path.join(o.out_dir, "plots", f"tissue_plot_{o.label}_genenetwork_multiplot.png")
        if os.path.exists(png):
            self.img = tk.PhotoImage(file=png)
            self.canvas.create_image(0, 0, anchor="nw", image=self.img)
            self.canvas.configure(scrollregion=(0, 0, self.img.width(), self.img.height()))
            self.nb.select(1)

    def _cancel(self):
        if self.run and not self.run.done and messagebox.askyesno("Cancel", "Stop this DEPICT run?"):
            self.run.cancel()

    def _open_out(self):
        p = os.path.join(self.v_out.get(), self.v_label.get())
        os.startfile(p if os.path.isdir(p) else self.v_out.get()) if os.path.isdir(self.v_out.get()) else None

    def _busy(self, b):
        for w in (self.b_check, self.b_run):
            w.configure(state="disabled" if b else "normal")
        self.configure(cursor="watch" if b else "")

    def _pump(self):
        self.after(200, self._pump)            # reschedule first: an error below must not stop the queue
        try:
            while True:
                kind, data = self.q.get_nowait()
                if kind == "checked":
                    self._after_detect(*data)
                elif kind == "prepared":
                    self._after_prepare(*data)
                elif kind == "error":
                    self._busy(False); self.check_lbl.configure(text="Problem with the input.")
                    messagebox.showerror(*data)
        except queue.Empty:
            pass

    def _close(self):
        if self.run and not self.run.done:
            if not messagebox.askyesno("Quit", "A DEPICT run is in progress. Stop it and quit?"):
                return
            self.run.cancel()
        self.destroy()


def main():
    App().mainloop()
