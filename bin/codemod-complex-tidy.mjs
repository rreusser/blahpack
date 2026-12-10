#!/usr/bin/env node
/**
* Tidies what bin/codemod-complex-scalars.mjs and bin/codemod-zdot-assign.mjs leave in base.js (ticket 0170):
*
*   1. `SCALAR.re = ONE; SCALAR.im = ZERO;` before a call, both parts constant: the call takes a module-level
*      constant instead (an existing `const CONE = new Complex128( ... )` of the same value, signed zeros included,
*      or a new one), and the two statements go.
*   2. `SCALAR.re = x; SCALAR.im = 0.0;` (an imaginary part of +0): the call takes RSCALAR, a module-level
*      `{ re, im }` whose `.im` is never written, and only `.re` is set.
*   4. A part of a module-level `{ re, im }` object that is only ever assigned +0: the writes go (it starts at 0.0).
*   3. `dotI = DOT[ 1 ];` (any `v = DOT[ k ]`) that nothing reads before the end of its statement list, when every
*      read of v in the function follows a write to v earlier in the reader's own statement list: the store goes; so does one that the next statement mentioning v overwrites.
*
* Each removes statements whose deletion no test could notice, since they rewrote a value the object or variable
* already held. Results are bit-identical.
*
*   node bin/codemod-complex-tidy.mjs [--write] [files...]
*/
import fs from 'node:fs';
import { parse } from 'acorn';
import * as walk from 'acorn-walk';

const argv = process.argv.slice( 2 );
const write = argv.includes( '--write' );
let files = argv.filter( ( x ) => !x.startsWith( '--' ) );
if ( !files.length ) files = fs.globSync( 'lib/*/*/lib/base.js' );
const SCALAR_NAME = /^SCALAR\d*$/;
const counts = { 'constant': 0, 'real': 0, 'dead': 0, 'zero': 0 };

for ( const f of files ) {
	let src = fs.readFileSync( f, 'utf8' );
	if ( !/^const \w+ = \{ 're'|= DOT\[/m.test( src ) ) continue;
	const ast = parse( src, { 'ecmaVersion': 'latest', 'sourceType': 'module', 'ranges': true } );
	const edits = [];
	const text = ( n ) => src.slice( n.start, n.end );

	// module-level numeric constants and Complex128 constants
	const nums = new Map();
	const cplx = [];
	for ( const st of ast.body ) {
		if ( st.type !== 'VariableDeclaration' || st.kind !== 'const' ) continue;
		for ( const d of st.declarations ) {
			const v = numValue( d.init, nums );
			if ( v !== null ) nums.set( d.id.name, v );
			else if ( d.init && d.init.type === 'NewExpression' && d.init.callee.name === 'Complex128' && d.init.arguments.length === 2 ) {
				const re = numValue( d.init.arguments[ 0 ], nums ), im = numValue( d.init.arguments[ 1 ], nums );
				if ( re !== null && im !== null ) cplx.push( { 'name': d.id.name, re, im } );
			}
		}
	}
	const newConsts = [];
	const constFor = ( re, im, reSrc, imSrc ) => {
		const hit = cplx.find( ( c ) => Object.is( c.re, re ) && Object.is( c.im, im ) );
		if ( hit ) return hit.name;
		let name = ( re === 1 && Object.is( im, 0 ) ) ? 'CONE' : ( Object.is( re, 0 ) && Object.is( im, 0 ) ) ? 'CZERO' : null;
		if ( !name || nums.has( name ) || cplx.some( ( c ) => c.name === name ) ) name = 'CSCALAR' + ( cplx.length + 1 );
		cplx.push( { name, re, im } );
		newConsts.push( `const ${name} = new Complex128( ${reSrc}, ${imSrc} );` );
		return name;
	};

	// 1, 2: runs of SCALAR part sets before the statement whose call reads them
	let rUsed = 0;
	const lists = [];
	walk.full( ast, ( n ) => {
		if ( n.type === 'BlockStatement' ) lists.push( n.body );
		else if ( n.type === 'SwitchCase' ) lists.push( n.consequent );
	} );
	for ( const list of lists ) {
		let i = 0;
		while ( i < list.length ) {
			const sets = new Map(); // name -> { re: stmt, im: stmt }
			let j = i;
			for ( ; j < list.length; j++ ) {
				const p = partSet( list[ j ] );
				if ( !p ) break;
				if ( !sets.has( p.obj ) ) sets.set( p.obj, {} );
				sets.get( p.obj )[ p.part ] = list[ j ];
			}
			if ( j === i || j >= list.length ) { i = j + 1; continue; }
			const user = list[ j ];
			let call = null;
			walk.simple( user, { CallExpression( c ) { if ( !call && c.arguments.some( ( a ) => a.type === 'Identifier' && sets.has( a.name ) ) ) call = c; } } );
			let rk = 0;
			for ( const [ obj, s ] of sets ) {
				if ( !s.re || !s.im || !call ) continue;
				const uses = [];
				walk.simple( user, { Identifier( id ) { if ( id.name === obj ) uses.push( id ); } } );
				if ( uses.length !== 1 || !call.arguments.includes( uses[ 0 ] ) ) continue;
				const reE = s.re.expression.right, imE = s.im.expression.right;
				const re = numValue( reE, nums ), im = numValue( imE, nums );
				if ( re !== null && im !== null ) {
					edits.push( del( s.re ), del( s.im ), { 's': uses[ 0 ].start, 'e': uses[ 0 ].end, 't': constFor( re, im, text( reE ), text( imE ) ) } );
					counts.constant++;
				} else if ( im !== null && Object.is( im, 0 ) ) {
					const r = 'RSCALAR' + ( rk ? rk + 1 : '' );
					rk++;
					rUsed = Math.max( rUsed, rk );
					edits.push( del( s.im ), { 's': s.re.expression.left.object.start, 'e': s.re.expression.left.object.end, 't': r }, { 's': uses[ 0 ].start, 'e': uses[ 0 ].end, 't': r } );
					counts.real++;
				}
			}
			i = j + 1;
		}
	}

	// 3. dead `v = DOT[ k ]` stores
	walk.full( ast, ( fn ) => {
		if ( fn.type !== 'FunctionDeclaration' ) return;
		const fnLists = [];
		walk.full( fn.body, ( n ) => {
			if ( n.type === 'BlockStatement' ) fnLists.push( n.body );
			else if ( n.type === 'SwitchCase' ) fnLists.push( n.consequent );
		} );
		const vars = new Set();
		walk.simple( fn.body, { AssignmentExpression( a ) { if ( isDotRead( a ) ) vars.add( a.left.name ); } } );
		for ( const v of vars ) {
			// every read must follow a write in its own statement list
			let local = true;
			walk.fullAncestor( fn.body, ( id, anc ) => {
				if ( id.type !== 'Identifier' || id.name !== v ) return;
				const par = anc[ anc.length - 2 ];
				if ( par.type === 'AssignmentExpression' && par.left === id && par.operator === '=' ) return;
				if ( par.type === 'VariableDeclarator' && par.id === id ) return;
				let ok = false;
				for ( let k = anc.length - 2; k >= 0 && !ok; k-- ) {
					const list = fnLists.find( ( l ) => l.includes( anc[ k + 1 ] ) );
					if ( !list ) continue;
					const at = list.indexOf( anc[ k + 1 ] );
					ok = list.slice( 0, at ).some( ( st ) => st.type === 'ExpressionStatement' && st.expression.type === 'AssignmentExpression' && st.expression.operator === '=' && st.expression.left.type === 'Identifier' && st.expression.left.name === v );
					break;
				}
				if ( !ok ) local = false;
			} );
			for ( const list of fnLists ) {
				list.forEach( ( st, at ) => {
					if ( st.type !== 'ExpressionStatement' || !isDotRead( st.expression ) || st.expression.left.name !== v ) return;
					const next = list.slice( at + 1 ).find( ( later ) => { let m = later.type === 'ExpressionStatement' && isDotRead( later.expression ) && later.expression.left.name === v; walk.simple( later, { Identifier( id ) { if ( id.name === v ) m = true; } } ); return m; } );
					if ( next && next.type === 'ExpressionStatement' && isDotRead( next.expression ) && next.expression.left.name === v ) { edits.push( del( st ) ); counts.dead++; }
				} );
			}
			if ( !local ) continue;
			for ( const list of fnLists ) {
				list.forEach( ( st, at ) => {
					if ( st.type !== 'ExpressionStatement' || !isDotRead( st.expression ) || st.expression.left.name !== v ) return;
					let read = false;
					for ( const later of list.slice( at + 1 ) ) walk.simple( later, { Identifier( id ) { if ( id.name === v ) read = true; } } );
					if ( !read && !edits.some( ( e ) => e.s === st.start ) ) { edits.push( del( st ) ); counts.dead++; }
				} );
			}
		}
	} );

	// 4. a part of a module-level { re, im } object that is only ever assigned +0 (it starts at 0.0)
	const partWrites = new Map();
	walk.simple( ast, { AssignmentExpression( a ) {
		if ( a.left.type !== 'MemberExpression' || a.left.computed || a.left.object.type !== 'Identifier' || !/^(re|im)$/.test( a.left.property.name ) ) return;
		const key = a.left.object.name + '.' + a.left.property.name;
		if ( !partWrites.has( key ) ) partWrites.set( key, [] );
		partWrites.get( key ).push( a );
	} } );
	for ( const [ key, ws ] of partWrites ) {
		const obj = key.split( '.' )[ 0 ];
		if ( !new RegExp( '^const ' + obj + " = \\{ 're': 0\\.0, 'im': 0\\.0 \\};", 'm' ).test( src ) ) continue;
		if ( !ws.every( ( a ) => a.operator === '=' && Object.is( numValue( a.right, nums ), 0 ) ) ) continue;
		for ( const a of ws ) {
			const st = stmtOf( ast, a );
			if ( st && !edits.some( ( e ) => e.s === st.start ) ) { edits.push( del( st ) ); counts.zero++; }
		}
	}

	if ( !edits.length ) continue;
	edits.sort( ( a, b ) => b.s - a.s );
	for ( const e of edits ) src = src.slice( 0, e.s ) + e.t + src.slice( e.e );

	// declarations: RSCALAR objects, new constants; drop SCALAR objects and variables no longer used
	const decls = [];
	for ( let k = 1; k <= rUsed; k++ ) {
		const nm = 'RSCALAR' + ( k > 1 ? k : '' );
		if ( !new RegExp( '^const ' + nm + ' = ', 'm' ).test( src ) ) decls.push( `const ${nm} = { 're': 0.0, 'im': 0.0 }; // real scalar argument: only .re is set, .im stays 0` );
	}
	decls.push( ...newConsts );
	if ( decls.length ) {
		const m = src.match( /^const SCALAR\d* = \{[^\n]*\n/m );
		const at = m ? m.index : src.indexOf( '\n// MAIN //' );
		src = src.slice( 0, at ) + decls.join( '\n' ) + '\n' + src.slice( at );
	}
	for ( const m of [ ...src.matchAll( /^const (SCALAR\d*) = \{[^\n]*\n/gm ) ] ) {
		if ( !new RegExp( '\\b' + m[ 1 ] + '\\b' ).test( src.replace( m[ 0 ], '' ) ) ) src = src.replace( m[ 0 ], '' );
	}
	src = dropUnusedLets( src );
	if ( newConsts.length && !/^import Complex128 from /m.test( src ) ) src = src.replace( /^(import [^\n]*\n)/m, "import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';\n$1" );
	if ( write ) fs.writeFileSync( f, src );
}
console.log( `constant scalars ${counts.constant}, real scalars ${counts.real}, dead stores ${counts.dead}, +0 part writes ${counts.zero}${write ? '' : ' (dry run)'}` );


// FUNCTIONS //

function numValue( n, nums ) {
	if ( !n ) return null;
	if ( n.type === 'Literal' && typeof n.value === 'number' ) return n.value;
	if ( n.type === 'Identifier' && nums.has( n.name ) ) return nums.get( n.name );
	if ( n.type === 'UnaryExpression' && n.operator === '-' ) { const v = numValue( n.argument, nums ); return v === null ? null : -v; }
	return null;
}

function stmtOf( ast, node ) {
	let out = null;
	walk.simple( ast, { ExpressionStatement( st ) { if ( st.expression === node ) out = st; } } );
	return out;
}

function partSet( st ) {
	if ( st.type !== 'ExpressionStatement' ) return null;
	const a = st.expression;
	if ( a.type !== 'AssignmentExpression' || a.operator !== '=' || a.left.type !== 'MemberExpression' || a.left.computed ) return null;
	if ( a.left.object.type !== 'Identifier' || !SCALAR_NAME.test( a.left.object.name ) || !/^(re|im)$/.test( a.left.property.name ) ) return null;
	return { 'obj': a.left.object.name, 'part': a.left.property.name };
}

function isDotRead( a ) {
	return a.type === 'AssignmentExpression' && a.operator === '=' && a.left.type === 'Identifier' && a.right.type === 'MemberExpression' && a.right.computed && a.right.object.type === 'Identifier' && a.right.object.name === 'DOT';
}

// A whole statement line, with its indentation and newline.
function del( st ) {
	return { 's': st.start, 'e': st.end, 't': '\u0000DEL' };
}

function dropUnusedLets( s ) {
	s = s.replace( /\n[\t ]*\u0000DEL[\t ]*(?=\n)/g, '' );
	return s.replace( /^(\t+let )([^;\n]+);$/gm, ( all, head, names ) => {
		const keep = names.split( ', ' ).filter( ( v ) => /=/.test( v ) || new RegExp( '\\b' + v + '\\b' ).test( s.replace( all, '' ) ) );
		return keep.length ? head + keep.join( ', ' ) + ';' : '\u0000LINE';
	} ).replace( /\n[\t ]*\/\*\* @type [^\n]*\*\/\n\u0000LINE(?=\n)/g, '' ).replace( /\n\u0000LINE(?=\n)/g, '' ); // a dropped let takes its own @type comment
}
