import type { Metadata } from 'next'
import { Inter } from 'next/font/google'
import './globals.css'

const inter = Inter({ subsets: ['latin'] })

export const metadata: Metadata = {
  title: 'Molecular Tumor Board',
  description: 'Clinical and genomic case viewer for molecular tumor boards',
  icons: {
    icon: 'elimu_logo.svg'
  }
}

export default function RootLayout({
  children,
}: {
  children: React.ReactNode
}) {
  return (
    // suppressHydrationWarning: password managers and similar extensions add attributes to <html>
    // before React hydrates (LastPass adds data-lastpass-safe-prompts-active), which React reports as
    // a mismatch. It applies to this element's own attributes only, not to the tree below it.
    <html lang="en" suppressHydrationWarning>
      <body className={inter.className}>{children}</body>
    </html>
  )
}