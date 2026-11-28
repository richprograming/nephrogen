"use client";

import { useEffect } from "react";
import { useI18n } from "@/lib/i18n";

export function ShortcutsModal({
  open,
  onClose,
}: {
  open: boolean;
  onClose: () => void;
}) {
  const { t } = useI18n();

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent) => {
      if (e.key === "Escape") onClose();
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [open, onClose]);

  if (!open) return null;

  const rows: Array<{ keys: string; desc: string }> = [
    { keys: "Ctrl + K", desc: t.shortcuts.cmdPalette },
    { keys: "1 – 7", desc: t.shortcuts.switchViews },
    { keys: "P", desc: t.shortcuts.guidedStory },
    { keys: "B", desc: t.shortcuts.toggleNotebook },
    { keys: "[", desc: t.shortcuts.toggleSidebar },
    { keys: "← / →", desc: t.shortcuts.stepBiopsies },
    { keys: "Ctrl + P", desc: t.shortcuts.printPdf },
    { keys: "?", desc: t.shortcuts.openHelp },
    { keys: "ESC", desc: t.shortcuts.closeModal },
  ];

  return (
    <div
      className="no-print fixed inset-0 z-50 flex items-center justify-center bg-zinc-950/35 px-4"
      onClick={onClose}
      role="dialog"
      aria-modal="true"
      aria-label={t.shortcuts.title}
    >
      <div
        className="w-full max-w-md border border-zinc-300 bg-white"
        onClick={(e) => e.stopPropagation()}
      >
        <div className="flex items-center justify-between border-b border-zinc-200 bg-[#FAFAFA] px-5 py-3">
          <h2 className="text-sm font-semibold text-zinc-950">{t.shortcuts.title}</h2>
          <button
            type="button"
            onClick={onClose}
            className="border border-zinc-200 bg-white px-2 py-0.5 font-mono text-xs text-zinc-600 hover:text-zinc-950"
          >
            ESC
          </button>
        </div>

        <div className="divide-y divide-zinc-100 px-5 py-2">
          {rows.map((r) => (
            <div key={r.keys} className="flex items-center justify-between py-2.5 text-xs">
              <span className="text-zinc-700">{r.desc}</span>
              <kbd className="border border-zinc-200 bg-[#FAFAFA] px-2 py-0.5 font-mono text-zinc-900">
                {r.keys}
              </kbd>
            </div>
          ))}
        </div>
      </div>
    </div>
  );
}
