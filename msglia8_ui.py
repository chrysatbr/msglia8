# msglia8_ui.py
# Desktop GUI for MSGLIA8 AI Agent (modelled on BrainCell AI Agent)
# Run: python msglia8_ui.py
# Requires: pip install anthropic

import sys
import os
import json
import threading
from pathlib import Path

for _candidate in [
    Path.home() / "AppData" / "Roaming" / "Python" / "Python311" / "site-packages",
    Path.home() / "AppData" / "Roaming" / "Python" / "Python312" / "site-packages",
    Path.home() / "miniconda3" / "Lib" / "site-packages",
    Path.home() / "anaconda3" / "Lib" / "site-packages",
]:
    if _candidate.exists() and str(_candidate) not in sys.path:
        sys.path.insert(0, str(_candidate))

import tkinter as tk
from tkinter import ttk, filedialog, scrolledtext
import anthropic

# ── Colours ───────────────────────────────────────────────────────────────────
BG       = "#f0f2f5"
PANEL    = "#ffffff"
ACCENT   = "#2563eb"
BTN_GRN  = "#2563eb"
BTN_DARK = "#e2e8f0"
FG       = "#1e293b"
FG_DIM   = "#64748b"
FG_ERR   = "#dc2626"
FG_OK    = "#16a34a"
TERM_BG  = "#1e293b"
TERM_FG  = "#e2e8f0"
BORDER   = "#cbd5e1"

MODEL_DEFAULT = "claude-sonnet-4-6"

SYSTEM = """You are an expert in computational neurobiology and the NEURON simulator.
You are working with MSGLIA8 — a computational model of microglia developed by Chrysoula Tsimperi,
based on the BrainCell/ASTRO framework by the Savtchenko/Rusakov Lab (UCL).

MSGLIA8 models microglia in four activation states:
  - Ramified (Homeostatic)
  - Hyper-ramified (Bushy)
  - Reactive (Activated)
  - Amoeboid (Phagocytic)

KEY MORPHOMETRIC REFERENCES:
  - Bolasco et al. 2018 (J Neurosci) — EM morphometry of microglia fine processes
  - Reddaway et al. 2023 (Front Neuroinformatics)
  - Torres-Platas et al. 2014 (J Neuroinflammation)

IMPORTANT BIOLOGICAL CONTEXT:
  The current nano-branching topology in MicrogliaNanoBranch.hoc is inherited from
  the astrocyte model (linear chain). Microglia fine processes (filopodia) based on
  Bolasco et al. 2018 EM data should branch laterally.
  Fine process dimensions: diameter 0.05-0.25 um, length 0.3-2.5 um.

RESPONSE STYLE:
  - Always reference the specific file and line number when suggesting changes.
  - Show a diff rather than the full file when changes are small.
  - Explain the underlying biophysics, not just the code.
"""

QUICK_QUESTIONS = [
    "Biophysics overview",
    "Ion channels",
    "Mechanoreceptors",
    "Microglia vs Astrocyte",
    "Neurons",
    "FUS",
    "Nano-branch topology",
    "Activation states",
]

QUICK_PROMPTS = {
    "Biophysics overview":      "Give a general overview of the biophysics implemented in MSGLIA8: membrane properties, passive and active mechanisms, and how they relate to microglia physiology.",
    "Ion channels":             "What ion channels are present in the Mechanisms/ folder? Describe their biophysical role and relevance to microglia.",
    "Mechanoreceptors":         "Are there any mechanoreceptor or mechanosensitive channels implemented in MSGLIA8? How do they relate to microglia mechanosensing?",
    "Microglia vs Astrocyte":   "Compare the MSGLIA8 microglia model with the BrainCell astrocyte model: what is shared, what is microglia-specific, and what still needs to be adapted?",
    "Neurons":                  "How does MSGLIA8 model microglia-neuron interactions? Are there synaptic or paracrine signalling mechanisms implemented?",
    "FUS":                      "Is there any implementation related to Focused Ultrasound Stimulation (FUS) in MSGLIA8? How could FUS effects on microglia be modelled?",
    "Nano-branch topology":     "How does the NanoBranch topology work in MicrogliaNanoBranch.hoc and how should it be changed for lateral branching per Bolasco et al. 2018?",
    "Activation states":        "Explain the four microglia activation states in MicrogliaStateParameters.hoc and their morphological and biophysical differences.",
}


class MSGLIA8App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("MSGLIA AI Agent")
        self.geometry("1100x720")
        self.minsize(900, 600)
        self.configure(bg=BG)
        self.repo_map  = None
        self.client    = None
        self.mode      = tk.StringVar(value="ask")
        self.history   = []          # conversation memory (current session only)
        self._build_ui()
        self._log("MSGLIA AI Agent — Ready to use\n", "header")
        self._log("1. Set your repository path in the left panel\n")
        self._log("2. Enter your Anthropic API key\n")
        self._log("3. Click ⚡ Connect & Index Repository\n")
        self._log("4. Type a question below or click a Quick Question button\n")

    # ── UI construction ────────────────────────────────────────────────────────

    def _build_ui(self):
        self.columnconfigure(1, weight=1)
        self.rowconfigure(0, weight=1)

        # Left panel
        left = tk.Frame(self, bg=PANEL, width=220)
        left.grid(row=0, column=0, sticky="nsew")
        left.grid_propagate(False)
        self._build_left(left)

        # Right panel
        right = tk.Frame(self, bg=BG)
        right.grid(row=0, column=1, sticky="nsew", padx=(2, 0))
        right.columnconfigure(0, weight=1)
        right.rowconfigure(0, weight=1)
        self._build_right(right)

    def _build_left(self, parent):
        pad = dict(padx=10, pady=4)

        # Title
        tk.Label(parent, text="MSGLIA AI Agent", bg=PANEL, fg=ACCENT,
                 font=("Consolas", 11, "bold")).pack(anchor="w", padx=10, pady=(12, 6))

        self._section(parent, "REPOSITORY")
        self.repo_var = tk.StringVar(value=str(Path.home() / "msglia8"))
        tk.Entry(parent, textvariable=self.repo_var, bg=BTN_DARK, fg=FG,
                 relief="flat", font=("Consolas", 8),
                 insertbackground=FG).pack(fill="x", **pad)
        tk.Button(parent, text="Browse...", command=self._browse,
                  bg=BTN_DARK, fg=FG, activebackground=ACCENT,
                  relief="flat", cursor="hand2").pack(fill="x", **pad)

        self._section(parent, "ANTHROPIC API KEY")
        self.key_var = tk.StringVar(value=os.environ.get("ANTHROPIC_API_KEY", ""))
        self.key_entry = tk.Entry(parent, textvariable=self.key_var, show="●",
                                  bg=BTN_DARK, fg=FG, relief="flat",
                                  font=("Consolas", 9), insertbackground=FG)
        self.key_entry.pack(fill="x", **pad)
        tk.Button(parent, text="Show/Hide", command=self._toggle_key,
                  bg=PANEL, fg=FG_DIM, relief="flat",
                  font=("Consolas", 8), cursor="hand2").pack(anchor="e", padx=10)

        self._section(parent, "MODEL")
        self.model_var = tk.StringVar(value=MODEL_DEFAULT)
        model_cb = ttk.Combobox(parent, textvariable=self.model_var,
                                font=("Consolas", 9), state="readonly")
        model_cb["values"] = [
            "claude-opus-5-5",
            "claude-sonnet-5-5",
            "claude-haiku-5-5",
            "claude-opus-5",
            "claude-sonnet-5",
            "claude-sonnet-4-6",
            "claude-haiku-4-5",
        ]
        model_cb.pack(fill="x", **pad)

        tk.Button(parent, text="⚡  Connect & Index Repository",
                  command=self._connect,
                  bg=BTN_GRN, fg="#000000", activebackground=ACCENT,
                  relief="flat", font=("Consolas", 9, "bold"),
                  cursor="hand2", pady=6).pack(fill="x", padx=10, pady=8)

        self._section(parent, "REPOSITORY INFO")
        self.info_mod = self._info_row(parent, "MOD files:")
        self.info_hoc = self._info_row(parent, "HOC files:")
        self.info_py  = self._info_row(parent, "Python files:")
        self.info_st  = self._info_row(parent, "Status:")

        tk.Button(parent, text="🗑  Clear Memory", command=self._clear_memory,
                  bg=BTN_DARK, fg=FG_ERR, activebackground="#4a1a1a",
                  relief="flat", font=("Consolas", 8),
                  cursor="hand2").pack(fill="x", padx=10, pady=(4, 0))

        self._section(parent, "QUICK QUESTIONS")
        for label in QUICK_QUESTIONS:
            tk.Button(parent, text=label, command=lambda l=label: self._quick(l),
                      bg=BTN_DARK, fg=FG, activebackground=BTN_GRN,
                      relief="flat", anchor="w", font=("Consolas", 8),
                      cursor="hand2", pady=3).pack(fill="x", padx=10, pady=1)

    def _build_right(self, parent):
        # Terminal output
        self.terminal = scrolledtext.ScrolledText(
            parent, bg=TERM_BG, fg=TERM_FG, font=("Consolas", 9),
            relief="flat", wrap="word", state="disabled",
            insertbackground=TERM_FG)
        self.terminal.grid(row=0, column=0, sticky="nsew", padx=8, pady=(8, 4))
        self.terminal.tag_config("header", foreground=ACCENT, font=("Consolas", 10, "bold"))
        self.terminal.tag_config("ok",     foreground=FG_OK)
        self.terminal.tag_config("err",    foreground=FG_ERR)
        self.terminal.tag_config("user",   foreground="#ffffff", font=("Consolas", 9, "bold"))
        self.terminal.tag_config("dim",    foreground=FG_DIM)

        # Mode tabs
        tab_bar = tk.Frame(parent, bg=BG)
        tab_bar.grid(row=1, column=0, sticky="ew", padx=8)
        for m, label in [("ask", "Ask / analyse"), ("modify", "Modify file"),
                         ("search", "Search files"), ("explain", "Explain file")]:
            tk.Radiobutton(tab_bar, text=label, variable=self.mode, value=m,
                           bg=BG, fg=FG, selectcolor=BTN_DARK,
                           activebackground=BG, activeforeground=ACCENT,
                           relief="flat", font=("Consolas", 9),
                           cursor="hand2").pack(side="left", padx=4, pady=4)

        # Input area
        input_frame = tk.Frame(parent, bg=BG)
        input_frame.grid(row=2, column=0, sticky="ew", padx=8, pady=(0, 8))
        input_frame.columnconfigure(0, weight=1)

        self.input_box = tk.Text(input_frame, height=3, bg=PANEL, fg=FG,
                                 font=("Consolas", 10), relief="flat",
                                 insertbackground=FG, wrap="word")
        self.input_box.grid(row=0, column=0, sticky="ew")
        self.input_box.insert("1.0", "Type a question about the MSGLIA8 codebase...")
        self.input_box.bind("<FocusIn>", self._clear_placeholder)
        self.input_box.bind("<Return>", self._on_enter)
        self.input_box.bind("<Shift-Return>", lambda e: None)

        tk.Button(input_frame, text="Send\n▶", command=self._send,
                  bg=BTN_GRN, fg="#000000", activebackground=ACCENT,
                  relief="flat", font=("Consolas", 9, "bold"),
                  cursor="hand2", width=6).grid(row=0, column=1, sticky="ns", padx=(4, 0))

        tk.Label(parent, text="Enter = Send  •  Shift+Enter = New line  •  Ctrl+Enter = Send",
                 bg=BG, fg=FG_DIM, font=("Consolas", 7)).grid(row=3, column=0, sticky="e", padx=8)

    # ── Helpers ───────────────────────────────────────────────────────────────

    def _section(self, parent, text):
        tk.Label(parent, text=f"☰ {text}", bg=PANEL, fg=FG_DIM,
                 font=("Consolas", 7, "bold")).pack(anchor="w", padx=10, pady=(10, 2))

    def _info_row(self, parent, label):
        f = tk.Frame(parent, bg=PANEL)
        f.pack(fill="x", padx=10, pady=1)
        tk.Label(f, text=label, bg=PANEL, fg=FG_DIM,
                 font=("Consolas", 8), width=12, anchor="w").pack(side="left")
        var = tk.StringVar(value="—")
        tk.Label(f, textvariable=var, bg=PANEL, fg=FG,
                 font=("Consolas", 8)).pack(side="left")
        return var

    def _log(self, text, tag=None):
        self.terminal.configure(state="normal")
        if tag:
            self.terminal.insert("end", text, tag)
        else:
            self.terminal.insert("end", text)
        self.terminal.configure(state="disabled")
        self.terminal.see("end")

    def _toggle_key(self):
        self.key_entry.config(show="" if self.key_entry.cget("show") == "●" else "●")

    def _browse(self):
        path = filedialog.askdirectory(title="Select MSGLIA8 repository folder")
        if path:
            self.repo_var.set(path)

    def _clear_placeholder(self, _event):
        if self.input_box.get("1.0", "end-1c") == "Type a question about the MSGLIA8 codebase...":
            self.input_box.delete("1.0", "end")

    def _quick(self, label):
        q = QUICK_PROMPTS.get(label, label)
        self.input_box.delete("1.0", "end")
        self.input_box.insert("1.0", q)
        self._send()

    def _clear_memory(self):
        self.history = []
        self._log("Memory cleared.\n", "dim")

    def _on_enter(self, event):
        if not (event.state & 0x1):  # Shift not held
            self._send()
            return "break"

    # ── Core actions ──────────────────────────────────────────────────────────

    def _connect(self):
        def run():
            repo = Path(self.repo_var.get())
            key  = self.key_var.get().strip()
            if not repo.exists():
                self._log(f"✗ Repository path not found: {repo}\n", "err")
                return
            if not key:
                self._log("✗ No API key provided.\n", "err")
                return
            os.environ["ANTHROPIC_API_KEY"] = key
            try:
                self.client = anthropic.Anthropic(api_key=key)
            except Exception as e:
                self._log(f"✗ Could not create Anthropic client: {e}\n", "err")
                return

            # Load or generate index
            map_path = repo / "msglia8_map.json"
            if map_path.exists():
                with open(map_path, encoding="utf-8") as f:
                    self.repo_map = json.load(f)
                self._log(f"✓ Loaded existing index: {map_path}\n", "ok")
            else:
                self._log("Building repository index...\n", "dim")
                self.repo_map = self._build_index(repo)
                map_path.write_text(json.dumps(self.repo_map, indent=2, ensure_ascii=False), encoding="utf-8")
                self._log(f"✓ Index saved to: {map_path}\n", "ok")

            n_mod = len(self.repo_map["mod"])
            n_hoc = len(self.repo_map["hoc"])
            n_py  = len(self.repo_map["py"])
            self.info_mod.set(str(n_mod))
            self.info_hoc.set(str(n_hoc))
            self.info_py.set(str(n_py))
            self.info_st.set("Ready")

            self.history = []

            # Test connection
            try:
                self.client.messages.create(
                    model=self.model_var.get(),
                    max_tokens=10,
                    messages=[{"role": "user", "content": "hi"}]
                )
                self._log("✓ API connection OK\n", "ok")
            except anthropic.AuthenticationError:
                self._log("✗ Invalid API key.\n", "err")
            except anthropic.PermissionDeniedError:
                self._log("✗ No API credits. Add credits at console.anthropic.com → Billing\n", "err")
            except Exception as e:
                self._log(f"✗ API error: {e}\n", "err")

        threading.Thread(target=run, daemon=True).start()

    def _send(self):
        if not self.client or not self.repo_map:
            self._log("✗ Please connect to the repository first.\n", "err")
            return
        text = self.input_box.get("1.0", "end-1c").strip()
        if not text or text == "Type a question about the MSGLIA8 codebase...":
            return
        self.input_box.delete("1.0", "end")
        mode = self.mode.get()
        self._log(f"\n> [{mode.upper()}] {text}\n", "user")

        def run():
            try:
                response = self._dispatch(mode, text)
                self._log(response + "\n")
            except anthropic.PermissionDeniedError:
                self._log("✗ No API credits. Add credits at console.anthropic.com → Billing\n", "err")
            except Exception as e:
                self._log(f"✗ Error: {e}\n", "err")

        threading.Thread(target=run, daemon=True).start()

    def _dispatch(self, mode, text):
        repo = Path(self.repo_var.get())
        if mode == "search":
            results = self._search(text, repo)
            return "Found files:\n" + "\n".join(f"  • {r}" for r in results) if results else "No matching files found."
        elif mode == "explain":
            content = self._read_file(repo, text)
            prompt  = f"FILE: {text}\n\n{content}\n\nProvide a comprehensive explanation of this file."
        elif mode == "modify":
            parts = text.split(" ", 1)
            filepath, instruction = (parts[0], parts[1]) if len(parts) == 2 else (text, "Explain what changes are needed.")
            content = self._read_file(repo, filepath)
            prompt  = f"FILE: {filepath}\n\n{content}\n\nTask: {instruction}\n\nReturn the complete modified file content."
        else:
            files   = self._search(text, repo)
            context = self._build_context(repo, files)
            prompt  = f"{context}\n\nQuestion: {text}"

        # Append user message to history
        self.history.append({"role": "user", "content": prompt})

        resp = self.client.messages.create(
            model=self.model_var.get(),
            max_tokens=4096,
            system=SYSTEM,
            messages=self.history
        )
        answer = resp.content[0].text

        # Append assistant reply to history
        self.history.append({"role": "assistant", "content": answer})

        return answer

    # ── Repository helpers ────────────────────────────────────────────────────

    def _search(self, query, repo):
        import re
        q = query.lower()
        results = []
        for m in self.repo_map["mod"]:
            score = sum([q in m["file"].lower(), q in m.get("title","").lower(),
                         q in m.get("suffix","").lower(),
                         any(q in ion for ion in m.get("ions",[])),
                         q in m.get("point_process","").lower()])
            if score: results.append((score, m["file"]))
        for h in self.repo_map["hoc"]:
            score = sum([q in h["file"].lower(),
                         any(q in p.lower() for p in h.get("procs",[])),
                         any(q in t.lower() for t in h.get("templates",[]))])
            if score: results.append((score, h["file"]))
        seen, unique = set(), []
        for _, path in sorted(results, reverse=True):
            if path not in seen:
                seen.add(path); unique.append(path)
        return unique[:8]

    def _read_file(self, repo, filepath, max_chars=12_000):
        try:
            content = (repo / filepath).read_text(encoding="utf-8", errors="ignore")
            return content[:max_chars] + "\n... [truncated]" if len(content) > max_chars else content
        except Exception as e:
            return f"[Could not read {filepath}: {e}]"

    def _build_context(self, repo, files):
        n = len(self.repo_map["mod"]), len(self.repo_map["hoc"]), len(self.repo_map["py"])
        ctx = f"Repository MSGLIA8: {n[0]} MOD, {n[1]} HOC, {n[2]} Python files.\n\n"
        for f in files:
            ctx += f"\n{'='*60}\nFILE: {f}\n{'='*60}\n{self._read_file(repo, f)}\n"
        return ctx

    def _build_index(self, repo):
        import re

        def parse_hoc(path):
            try: text = path.read_text(encoding="utf-8", errors="ignore")
            except: text = ""
            return {"file": str(path.relative_to(repo)).replace("\\","/"),
                    "procs": re.findall(r'\bproc\s+(\w+)', text)[:20],
                    "funcs": re.findall(r'\bfunc\s+(\w+)', text)[:20],
                    "templates": re.findall(r'\bbegintemplate\s+(\w+)', text)[:10],
                    "size": len(text)}

        def parse_mod(path):
            try: text = path.read_text(encoding="utf-8", errors="ignore")
            except: text = ""
            m1 = re.search(r'TITLE\s+(.+)', text)
            m2 = re.search(r'SUFFIX\s+(\w+)', text)
            m3 = re.search(r'POINT_PROCESS\s+(\w+)', text)
            return {"file": str(path.relative_to(repo)).replace("\\","/"),
                    "title": m1.group(1).strip() if m1 else "",
                    "suffix": m2.group(1) if m2 else "",
                    "ions": re.findall(r'USEION\s+(\w+)', text),
                    "point_process": m3.group(1) if m3 else "", "size": len(text)}

        def parse_py(path):
            try: text = path.read_text(encoding="utf-8", errors="ignore")
            except: text = ""
            return {"file": str(path.relative_to(repo)).replace("\\","/"),
                    "functions": re.findall(r'^def\s+(\w+)', text, re.MULTILINE)[:20],
                    "classes": re.findall(r'^class\s+(\w+)', text, re.MULTILINE)[:10],
                    "size": len(text)}

        return {
            "hoc": [parse_hoc(p) for p in sorted(repo.rglob("*.hoc"))],
            "mod": [parse_mod(p) for p in sorted(repo.rglob("*.mod"))],
            "py":  [parse_py(p)  for p in sorted(repo.rglob("*.py"))
                    if p.name not in ("msglia8_mapper.py","msglia8_agent.py","msglia8_ui.py")],
        }


if __name__ == "__main__":
    app = MSGLIA8App()
    app.mainloop()
