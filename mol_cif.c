/*
 *  Molecules of chemistry and biology files, written as mmCIF - see mol_cif.h.
 *
 *  - PDB, the former format of the Protein Data Bank, in columns: the first
 *    model of the file. A HETATM record that comes before the end of its chain
 *    (TER) is a modified residue of it, and not a ligand.
 *  - MOL and SDF (V2000 and V3000), MOL2 and XYZ: the first molecule.
 *
 *  A MOL file may be a drawing, flat and in units of its own: it is brought to
 *  the length of real bonds, since what draws the atoms finds the bonds by the
 *  distances.
 */

#include "mol_cif.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* more than any program would draw */
#define MAX_ATOMS 2000000

typedef struct
{
	const char *p, *end;
} Text;

typedef struct
{
	const char *s;
	size_t n;
} Str;

typedef struct
{
	char *s;
	size_t n, cap;
	int err;
} Out;

typedef struct
{
	double p[3];
	Str symbol;
} Atom;

typedef struct
{
	Atom *a;
	size_t n, cap;
} Molecule;

/* ---- text ---- */

static int blank(char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\f' || c == '\v'; }
static int digit(char c) { return c >= '0' && c <= '9'; }
static int letter(char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z'); }

/* The next line, without its end. 0 after the last one. */
static int next_line(Text *t, Str *l)
{
	if (t->p >= t->end) return 0;
	l->s = t->p;
	while (t->p < t->end && *t->p != '\n' && *t->p != '\r') t->p++;
	l->n = (size_t)(t->p - l->s);
	if (t->p < t->end && *t->p == '\r') t->p++;
	if (t->p < t->end && *t->p == '\n') t->p++;
	return 1;
}

static Str trim(Str s)
{
	while (s.n && blank(*s.s)) { s.s++; s.n--; }
	while (s.n && blank(s.s[s.n - 1])) s.n--;
	return s;
}

/* Columns from the first to the last one, that count from 1 as in the
 * specifications, without the blanks around. */
static Str cols(Str l, size_t first, size_t last)
{
	Str r;
	r.s = l.s;
	r.n = 0;
	if (l.n < first) return r;
	r.s = l.s + first - 1;
	r.n = (last < l.n ? last : l.n) - first + 1;
	return trim(r);
}

/* The next word of a line, which it is taken from. */
static Str word(Str *l)
{
	Str w;
	*l = trim(*l);
	w.s = l->s;
	w.n = 0;
	while (l->n && !blank(*l->s)) { l->s++; l->n--; w.n++; }
	return w;
}

static int starts(Str l, const char *with)
{
	const size_t n = strlen(with);
	return l.n >= n && !memcmp(l.s, with, n);
}

static int number(Str s, double *v)
{
	double r = 0, scale = 1;
	size_t i = 0;
	int digits = 0, neg = 0, exp = 0, eneg = 0;
	if (i < s.n && (s.s[i] == '-' || s.s[i] == '+')) neg = s.s[i++] == '-';
	for (; i < s.n && digit(s.s[i]); i++, digits++) r = r * 10 + (s.s[i] - '0');
	if (i < s.n && s.s[i] == '.')
		for (i++; i < s.n && digit(s.s[i]); i++, digits++) r += (s.s[i] - '0') * (scale /= 10);
	if (!digits) return 0;
	if (i < s.n && (s.s[i] == 'e' || s.s[i] == 'E' || s.s[i] == 'd' || s.s[i] == 'D'))
	{
		i++;
		if (i < s.n && (s.s[i] == '-' || s.s[i] == '+')) eneg = s.s[i++] == '-';
		if (i >= s.n) return 0;
		for (; i < s.n && digit(s.s[i]) && exp < 100; i++) exp = exp * 10 + (s.s[i] - '0');
		for (; exp; exp--) r = eneg ? r / 10 : r * 10;
	}
	if (i != s.n || !(r < 1e6)) return 0;
	*v = neg ? -r : r;
	return 1;
}

/* A count, or a number of an atom; -1 if it is none. */
static long whole(Str s)
{
	long r = 0;
	size_t i;
	if (!s.n || s.n > 8) return -1;
	for (i = 0; i < s.n; i++)
	{
		if (!digit(s.s[i])) return -1;
		r = r * 10 + (s.s[i] - '0');
	}
	return r;
}

/* ---- what is written ---- */

static void put(Out *o, const char *s, size_t n)
{
	if (o->err) return;
	if (o->n + n > o->cap)
	{
		const size_t cap = (o->n + n) * 2;
		char *more = realloc(o->s, cap);
		if (!more)
		{
			o->err = 1;
			return;
		}
		o->s = more;
		o->cap = cap;
	}
	memcpy(o->s + o->n, s, n);
	o->n += n;
}

static void put_text(Out *o, const char *s) { put(o, s, strlen(s)); }

/* a value of the table, between quotes that it does not hold */
static void put_value(Out *o, Str s)
{
	const char *q = memchr(s.s, '"', s.n) ? "'" : "\"";
	if (!s.n)
	{
		put_text(o, " .");
		return;
	}
	put_text(o, " ");
	put(o, q, 1);
	put(o, s.s, s.n);
	put(o, q, 1);
}

static void put_number(Out *o, double v)
{
	char b[24];
	int i = sizeof(b), k;
	unsigned long long n = (unsigned long long)(fabs(v) * 10000 + 0.5);
	for (k = 0; k < 4 || n || k == 4; k++)
	{
		if (k == 4) b[--i] = '.';
		b[--i] = (char)('0' + n % 10);
		n /= 10;
	}
	if (v < 0) b[--i] = '-';
	b[--i] = ' ';
	put(o, b + i, sizeof(b) - (size_t)i);
}

/* ---- PDB ---- */

/* The element: columns 77 and 78, that older files do not have, or the name of
 * the atom, whose symbol ends at column 14. */
static Str pdb_element(Str l)
{
	Str e = cols(l, 77, 78);
	if (e.n && letter(e.s[0]) && (e.n == 1 || letter(e.s[1]))) return e;
	e = cols(l, 13, 14);
	if (e.n == 2 && digit(e.s[0])) { e.s++; e.n--; }
	/* names of four letters start one column early: HG21, HH11 */
	if (e.n == 2 && (e.s[0] == 'H' || !letter(e.s[1]))) e.n = 1;
	return e;
}

static int read_pdb(Text t, Out *o, size_t *count)
{
	const char *ter[256];
	Text u = t;
	Str l;
	double v;
	int k;
	memset(ter, 0, sizeof(ter));
	while (next_line(&u, &l) && !starts(l, "ENDMDL"))
		if (starts(l, "TER") && l.n >= 22) ter[(unsigned char)l.s[21]] = l.s;
	put_text(o, "data_pdb\nloop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_alt_id\n"
	            "_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.auth_seq_id\n"
	            "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n");
	while (next_line(&t, &l) && !starts(l, "ENDMDL"))
	{
		const int atom = starts(l, "ATOM  "), het = starts(l, "HETATM");
		Str x[3], comp, chain, seq, none = {"", 0};
		int polymer;
		if ((!atom && !het) || l.n < 54) continue;
		for (k = 0; k < 3; k++)
		{
			x[k] = cols(l, 31 + 8 * (size_t)k, 38 + 8 * (size_t)k);
			if (!number(x[k], &v)) break;
		}
		if (k < 3) continue;
		if (++*count > MAX_ATOMS) return MOL_ERR_BITSTREAM;
		comp = cols(l, 18, 20);
		if (!comp.n) { comp.s = "UNK"; comp.n = 3; }
		chain = cols(l, 22, 22);
		if (!chain.n) { chain.s = "_"; chain.n = 1; }
		seq = cols(l, 23, 27);
		if (!seq.n) { seq.s = "0"; seq.n = 1; }
		polymer = atom || l.s < ter[(unsigned char)l.s[21]];
		put_text(o, polymer ? "ATOM" : "HETATM");
		put_value(o, pdb_element(l));
		put_value(o, cols(l, 13, 16));
		put_value(o, cols(l, 17, 17));
		put_value(o, comp);
		put_value(o, chain);
		put_value(o, polymer ? seq : none);
		put_value(o, seq);
		for (k = 0; k < 3; k++)
		{
			put_text(o, " ");
			put(o, x[k].s, x[k].n);
		}
		put_text(o, "\n");
	}
	return MOL_OK;
}

/* ---- small molecules ---- */

static int add_atom(Molecule *m, Str symbol, const Str x[3])
{
	Atom *a;
	int k;
	if (m->n >= MAX_ATOMS) return MOL_ERR_BITSTREAM;
	if (m->n == m->cap)
	{
		const size_t cap = m->cap ? m->cap * 2 : 256;
		Atom *more = realloc(m->a, cap * sizeof(Atom));
		if (!more) return MOL_ERR_MEMORY;
		m->a = more;
		m->cap = cap;
	}
	a = &m->a[m->n];
	for (k = 0; k < 3; k++)
		if (!number(x[k], &a->p[k])) return MOL_ERR_BITSTREAM;
	a->symbol = symbol;
	m->n++;
	return MOL_OK;
}

static int is_hydrogen(const Atom *a) { return a->symbol.n == 1 && (*a->symbol.s == 'H' || *a->symbol.s == 'D'); }

/* the bonds of a drawing, that measures them */
typedef struct
{
	double sum;
	size_t n;
} Lengths;

static void add_bond(const Molecule *m, Lengths *len, long i, long j)
{
	const Atom *a, *b;
	double d;
	if (i < 1 || j < 1 || (size_t)i > m->n || (size_t)j > m->n) return;
	a = &m->a[i - 1];
	b = &m->a[j - 1];
	if (is_hydrogen(a) || is_hydrogen(b)) return;
	d = (a->p[0] - b->p[0]) * (a->p[0] - b->p[0]) + (a->p[1] - b->p[1]) * (a->p[1] - b->p[1]);
	len->sum += sqrt(d);
	len->n++;
}

static void scale_drawing(Molecule *m, const Lengths *len)
{
	double mean, by;
	size_t i;
	int k;
	if (!len->n) return;
	for (i = 0; i < m->n; i++)
		if (m->a[i].p[2] != 0) return;
	mean = len->sum / len->n;
	if (mean < 1e-6 || (mean > 1.3 && mean < 1.6)) return;
	by = 1.45 / mean;
	for (i = 0; i < m->n; i++)
		for (k = 0; k < 2; k++) m->a[i].p[k] *= by;
}

static int read_mol(Text t, Molecule *m)
{
	Lengths len = {0, 0};
	Str l, w, x[3];
	long na, nb, i;
	int err = MOL_OK, k;
	for (k = 0; k < 4; k++)
		if (!next_line(&t, &l)) return MOL_ERR_BITSTREAM;
	if (l.n >= 39 && starts(cols(l, 34, 39), "V3000"))
	{
		int part = 0;
		while (err == MOL_OK && next_line(&t, &l) && !starts(l, "M  END") && !starts(l, "$$$$"))
		{
			if (!starts(l, "M  V30 ")) continue;
			l.s += 7;
			l.n -= 7;
			if (starts(l, "BEGIN ATOM")) part = 1;
			else if (starts(l, "BEGIN BOND")) part = 2;
			else if (starts(l, "END")) part = 0;
			else if (part == 1)
			{
				/* number, symbol, place */
				word(&l);
				w = word(&l);
				for (k = 0; k < 3; k++) x[k] = word(&l);
				err = add_atom(m, w, x);
			}
			else if (part == 2)
			{
				word(&l);
				word(&l);
				na = whole(word(&l));
				nb = whole(word(&l));
				add_bond(m, &len, na, nb);
			}
		}
	}
	else
	{
		na = whole(cols(l, 1, 3));
		nb = whole(cols(l, 4, 6));
		if (na < 0 || nb < 0) return MOL_ERR_BITSTREAM;
		for (i = 0; i < na && err == MOL_OK; i++)
		{
			if (!next_line(&t, &l)) return MOL_ERR_BITSTREAM;
			for (k = 0; k < 3; k++) x[k] = cols(l, 1 + 10 * (size_t)k, 10 + 10 * (size_t)k);
			err = add_atom(m, cols(l, 32, 34), x);
		}
		for (i = 0; i < nb && err == MOL_OK && next_line(&t, &l); i++)
			add_bond(m, &len, whole(cols(l, 1, 3)), whole(cols(l, 4, 6)));
	}
	if (err == MOL_OK) scale_drawing(m, &len);
	return err;
}

static int read_mol2(Text t, Molecule *m)
{
	Str l, w, x[3];
	int part = 0, err = MOL_OK, k;
	while (err == MOL_OK && next_line(&t, &l))
	{
		if (starts(l, "@<TRIPOS>"))
		{
			if (part) break;
			part = starts(l, "@<TRIPOS>ATOM");
			continue;
		}
		if (!part || !trim(l).n || *l.s == '#') continue;
		/* number, name, place, type: the element, then a dot and more */
		word(&l);
		word(&l);
		for (k = 0; k < 3; k++) x[k] = word(&l);
		w = word(&l);
		for (k = 0; (size_t)k < w.n && w.s[k] != '.'; k++)
			;
		w.n = (size_t)k;
		/* lone pairs and dummies */
		if ((w.n == 2 && w.s[0] == 'L' && w.s[1] == 'P') || (w.n == 2 && w.s[0] == 'D' && w.s[1] == 'u')) continue;
		err = add_atom(m, w, x);
	}
	return err;
}

static int read_xyz(Text t, long n, Molecule *m)
{
	Str l, w, x[3];
	int err = MOL_OK, k;
	next_line(&t, &l);
	next_line(&t, &l);
	for (; n && err == MOL_OK; n--)
	{
		if (!next_line(&t, &l)) return MOL_ERR_BITSTREAM;
		w = word(&l);
		for (k = 0; k < 3; k++) x[k] = word(&l);
		/* a list of points has numbers there */
		if (!w.n || !letter(*w.s)) return MOL_ERR_BITSTREAM;
		err = add_atom(m, w, x);
	}
	return err;
}

static int is_pdb_record(Str l)
{
	static const char *const names[] = {"HEADER", "ATOM  ", "HETATM", "CRYST1", "REMARK", "MODEL ", "TITLE ", "COMPND"};
	size_t i;
	for (i = 0; i < sizeof(names) / sizeof(names[0]); i++)
		if (starts(l, names[i])) return 1;
	return 0;
}

int mol_to_cif(const char *data, size_t size, char **out, size_t *out_size)
{
	Text t, u;
	Str l;
	Out o = {NULL, 0, 0, 0};
	Molecule m = {NULL, 0, 0};
	size_t count = 0, i;
	int err = MOL_ERR_BITSTREAM, k, tripos = 0, mol = 0;
	long n = -1;
	*out = NULL;
	*out_size = 0;
	if (size >= 3 && !memcmp(data, "\xEF\xBB\xBF", 3)) { data += 3; size -= 3; }
	t.p = data;
	t.end = data + size;

	/* the counts of a MOL file are on its fourth line, after three free ones */
	for (u = t, k = 0; k < 4 && next_line(&u, &l); k++)
	{
		if (!k) n = whole(trim(l));
		if (k == 3 && l.n >= 6 && whole(cols(l, 1, 3)) >= 0 && whole(cols(l, 4, 6)) >= 0) mol = 1;
	}
	for (u = t; !mol && next_line(&u, &l);)
	{
		if (starts(l, "@<TRIPOS>")) { tripos = 1; break; }
		if (is_pdb_record(l)) break;
	}
	if (mol) err = read_mol(t, &m);
	else if (tripos) err = read_mol2(t, &m);
	else if (n > 0) err = read_xyz(t, n, &m);
	else err = read_pdb(t, &o, &count);

	if (err == MOL_OK && m.n)
	{
		put_text(&o, "data_molecule\nloop_\n_atom_site.type_symbol\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n");
		for (i = 0; i < m.n; i++)
		{
			put_value(&o, m.a[i].symbol);
			for (k = 0; k < 3; k++) put_number(&o, m.a[i].p[k]);
			put_text(&o, "\n");
		}
		count = m.n;
	}
	free(m.a);
	if (err == MOL_OK && o.err) err = MOL_ERR_MEMORY;
	if (err == MOL_OK && !count) err = MOL_ERR_EMPTY;
	if (err != MOL_OK)
	{
		free(o.s);
		return err;
	}
	*out = o.s;
	*out_size = o.n;
	return MOL_OK;
}
