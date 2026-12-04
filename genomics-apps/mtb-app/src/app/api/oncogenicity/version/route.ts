import { NextResponse } from 'next/server';
import { fetchReleasedPredictorVersion } from '@/lib/oncogenicity';

export async function GET() {
    try {
        const version = await fetchReleasedPredictorVersion();

        return NextResponse.json({ version });
    } catch (error) {
        const message = error instanceof Error ? error.message : 'Unknown error';
        return NextResponse.json({ error: message }, { status: 500 });
    }
}
