import { NextRequest, NextResponse } from 'next/server';
import { fetchSvPredictionBundle, PredictorRequestError } from '@/lib/oncogenicity';

// One structural variant's oncogenicity prediction: its VCF row and build, and the optional tumor type
export async function POST(request: NextRequest) {
    try {
        const body = await request.json() as { build?: string; vcf?: string; tumorType?: string };

        if (!body.build || !body.vcf) {
            return NextResponse.json({ error: 'build and vcf are required' }, { status: 400 });
        }

        const bundle = await fetchSvPredictionBundle(body.build, body.vcf, body.tumorType);

        return NextResponse.json({ bundle });
    } catch (error) {
        const message = error instanceof Error ? error.message : 'Unknown error';
        // The predictor's 400 (row refused) and 502 (genomics server couldn't find the genes) are passed on
        return NextResponse.json({ error: message }, { status: error instanceof PredictorRequestError ? error.status : 500 });
    }
}
