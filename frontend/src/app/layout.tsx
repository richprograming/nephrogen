import type { Metadata } from "next";
import { IBM_Plex_Mono, IBM_Plex_Sans } from "next/font/google";
import { I18nProvider } from "@/lib/i18n";
import { WorkspaceProvider } from "@/lib/workspace";
import "./globals.css";

const ibmPlexSans = IBM_Plex_Sans({
  subsets: ["latin"],
  weight: ["400", "500", "600", "700"],
  variable: "--font-ibm-plex-sans",
  display: "swap",
});

const ibmPlexMono = IBM_Plex_Mono({
  subsets: ["latin"],
  weight: ["400", "500", "600"],
  variable: "--font-ibm-plex-mono",
  display: "swap",
});

export const metadata: Metadata = {
  title: "NEPHROGEN — Kidney Allograft Computational Research Platform",
  description:
    "Retrospective computational biology research workbench investigating kidney allograft transcriptomics, single-cell cellular states, and cross-compartment immunobiology.",
};

export default function RootLayout({ children }: { children: React.ReactNode }) {
  return (
    <html lang="en" className={`${ibmPlexSans.variable} ${ibmPlexMono.variable}`}>
      <body className="min-h-screen bg-white font-sans text-zinc-900 antialiased selection:bg-zinc-900 selection:text-white">
        <I18nProvider>
          <WorkspaceProvider>{children}</WorkspaceProvider>
        </I18nProvider>
      </body>
    </html>
  );
}
