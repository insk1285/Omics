import "./globals.css";
import type { ReactNode } from "react";

export const metadata = { title: "OmicsMechanism: RNA-seq 분석 의뢰", robots: { index: false, follow: false } };

export default function RootLayout({ children }: { children: ReactNode }) {
  return (
    <html lang="ko">
      <body>
        <header className="top">
          <a href="/" className="brand">OmicsMechanism</a>
          <span className="tag">Standard workflow · 연구용 (Research use only)</span>
        </header>
        <main>{children}</main>
      </body>
    </html>
  );
}
