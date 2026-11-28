"use client";

import { createContext, useCallback, useContext, useEffect, useState } from "react";

export interface SavedBiopsy {
  sample_id: string;
  d96: string;
  archetype_label: string;
  discordance_abmr: string;
  saved_at: string;
}

export interface SavedGene {
  symbol: string;
  saved_at: string;
}

interface WorkspaceContextValue {
  savedBiopsies: SavedBiopsy[];
  savedGenes: SavedGene[];
  recentBiopsies: SavedBiopsy[];
  recentGenes: string[];
  notes: string;
  toastMessage: string | null;
  toggleSaveBiopsy: (item: Omit<SavedBiopsy, "saved_at">) => void;
  isBiopsySaved: (sampleId: string) => boolean;
  toggleSaveGene: (symbol: string) => void;
  isGeneSaved: (symbol: string) => boolean;
  recordRecentBiopsy: (item: Omit<SavedBiopsy, "saved_at">) => void;
  recordRecentGene: (symbol: string) => void;
  setNotes: (text: string) => void;
  clearSaved: () => void;
  notify: (msg: string) => void;
}

const STORAGE_KEY = "nephrogen_workspace_v1";

const WorkspaceContext = createContext<WorkspaceContextValue>({
  savedBiopsies: [],
  savedGenes: [],
  recentBiopsies: [],
  recentGenes: [],
  notes: "",
  toastMessage: null,
  toggleSaveBiopsy: () => undefined,
  isBiopsySaved: () => false,
  toggleSaveGene: () => undefined,
  isGeneSaved: () => false,
  recordRecentBiopsy: () => undefined,
  recordRecentGene: () => undefined,
  setNotes: () => undefined,
  clearSaved: () => undefined,
  notify: () => undefined,
});

export function WorkspaceProvider({ children }: { children: React.ReactNode }) {
  const [savedBiopsies, setSavedBiopsies] = useState<SavedBiopsy[]>([]);
  const [savedGenes, setSavedGenes] = useState<SavedGene[]>([]);
  const [recentBiopsies, setRecentBiopsies] = useState<SavedBiopsy[]>([]);
  const [recentGenes, setRecentGenes] = useState<string[]>([]);
  const [notes, setNotesState] = useState<string>("");
  const [toastMessage, setToastMessage] = useState<string | null>(null);
  const [hydrated, setHydrated] = useState(false);

  useEffect(() => {
    try {
      const raw = window.localStorage.getItem(STORAGE_KEY);
      if (raw) {
        const parsed = JSON.parse(raw) as {
          savedBiopsies?: SavedBiopsy[];
          savedGenes?: SavedGene[];
          recentBiopsies?: SavedBiopsy[];
          recentGenes?: string[];
          notes?: string;
        };
        if (Array.isArray(parsed.savedBiopsies)) setSavedBiopsies(parsed.savedBiopsies);
        if (Array.isArray(parsed.savedGenes)) setSavedGenes(parsed.savedGenes);
        if (Array.isArray(parsed.recentBiopsies)) setRecentBiopsies(parsed.recentBiopsies);
        if (Array.isArray(parsed.recentGenes)) setRecentGenes(parsed.recentGenes);
        if (typeof parsed.notes === "string") setNotesState(parsed.notes);
      }
    } catch {
      // Ignore storage errors
    } finally {
      setHydrated(true);
    }
  }, []);

  useEffect(() => {
    if (!hydrated) return;
    try {
      window.localStorage.setItem(
        STORAGE_KEY,
        JSON.stringify({ savedBiopsies, savedGenes, recentBiopsies, recentGenes, notes })
      );
    } catch {
      // Ignore storage errors
    }
  }, [savedBiopsies, savedGenes, recentBiopsies, recentGenes, notes, hydrated]);

  const notify = useCallback((msg: string) => {
    setToastMessage(msg);
  }, []);

  useEffect(() => {
    if (!toastMessage) return;
    const timer = window.setTimeout(() => setToastMessage(null), 2200);
    return () => window.clearTimeout(timer);
  }, [toastMessage]);

  const isBiopsySaved = useCallback(
    (sampleId: string) => savedBiopsies.some((b) => b.sample_id === sampleId),
    [savedBiopsies]
  );

  const toggleSaveBiopsy = useCallback(
    (item: Omit<SavedBiopsy, "saved_at">) => {
      setSavedBiopsies((prev) => {
        const exists = prev.some((b) => b.sample_id === item.sample_id);
        if (exists) {
          notify(`Removed ${item.sample_id}`);
          return prev.filter((b) => b.sample_id !== item.sample_id);
        }
        notify(`Saved ${item.sample_id}`);
        return [{ ...item, saved_at: new Date().toISOString() }, ...prev];
      });
    },
    [notify]
  );

  const isGeneSaved = useCallback(
    (symbol: string) => savedGenes.some((g) => g.symbol === symbol.toUpperCase()),
    [savedGenes]
  );

  const toggleSaveGene = useCallback(
    (symbol: string) => {
      const sym = symbol.trim().toUpperCase();
      if (!sym) return;
      setSavedGenes((prev) => {
        const exists = prev.some((g) => g.symbol === sym);
        if (exists) {
          notify(`Removed ${sym}`);
          return prev.filter((g) => g.symbol !== sym);
        }
        notify(`Saved ${sym}`);
        return [{ symbol: sym, saved_at: new Date().toISOString() }, ...prev];
      });
    },
    [notify]
  );

  const recordRecentBiopsy = useCallback((item: Omit<SavedBiopsy, "saved_at">) => {
    setRecentBiopsies((prev) => {
      const filtered = prev.filter((b) => b.sample_id !== item.sample_id);
      return [{ ...item, saved_at: new Date().toISOString() }, ...filtered].slice(0, 8);
    });
  }, []);

  const recordRecentGene = useCallback((symbol: string) => {
    const sym = symbol.trim().toUpperCase();
    if (!sym) return;
    setRecentGenes((prev) => [sym, ...prev.filter((g) => g !== sym)].slice(0, 8));
  }, []);

  const setNotes = useCallback((text: string) => {
    setNotesState(text);
  }, []);

  const clearSaved = useCallback(() => {
    setSavedBiopsies([]);
    setSavedGenes([]);
    setRecentBiopsies([]);
    setRecentGenes([]);
    setNotesState("");
    notify("Workspace notebook cleared");
  }, [notify]);

  return (
    <WorkspaceContext.Provider
      value={{
        savedBiopsies,
        savedGenes,
        recentBiopsies,
        recentGenes,
        notes,
        toastMessage,
        toggleSaveBiopsy,
        isBiopsySaved,
        toggleSaveGene,
        isGeneSaved,
        recordRecentBiopsy,
        recordRecentGene,
        setNotes,
        clearSaved,
        notify,
      }}
    >
      {children}
      {toastMessage && (
        <div
          role="status"
          aria-live="polite"
          className="no-print fixed bottom-5 right-5 z-50 border border-zinc-900 bg-zinc-950 px-3.5 py-2 font-mono text-xs text-white"
        >
          {toastMessage}
        </div>
      )}
    </WorkspaceContext.Provider>
  );
}

export function useWorkspace(): WorkspaceContextValue {
  return useContext(WorkspaceContext);
}
