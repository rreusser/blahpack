import { main } from './benchcore.mjs';
await main( 'zher2k', new URL( '.', import.meta.url ).pathname.replace( /\/$/, '' ) );
