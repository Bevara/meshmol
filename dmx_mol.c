/*
 *			GPAC - Multimedia Framework C SDK
 *
 *  This file is part of GPAC / molecule reader filter.
 *
 *  It writes the molecules of PDB, MOL, SDF, MOL2 and XYZ files as mmCIF, for the
 *  filter that reads this one (meshcif), which is followed by the filter that
 *  draws (mesh3d). The conversion (mol_cif.c) has no GPAC dependency.
 */

#include <gpac/filters.h>
#include <gpac/constants.h>
#include <stdlib.h>
#include <string.h>

#include "mol_cif.h"

typedef struct
{
	GF_FilterPid *ipid, *opid;
	Bool done;
} GF_MolDmxCtx;

static GF_Err moldmx_configure_pid(GF_Filter *filter, GF_FilterPid *pid, Bool is_remove)
{
	GF_MolDmxCtx *ctx = (GF_MolDmxCtx *)gf_filter_get_udta(filter);

	if (is_remove)
	{
		if (ctx->opid)
			gf_filter_pid_remove(ctx->opid);
		ctx->opid = ctx->ipid = NULL;
		return GF_OK;
	}
	if (!gf_filter_pid_check_caps(pid))
		return GF_NOT_SUPPORTED;

	ctx->ipid = pid;
	gf_filter_pid_set_framing_mode(pid, GF_TRUE);
	if (!ctx->opid)
		ctx->opid = gf_filter_pid_new(filter);
	if (!ctx->opid)
		return GF_OUT_OF_MEM;
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STREAM_TYPE, &PROP_UINT(GF_STREAM_FILE));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_FILE_EXT, &PROP_STRING("mmcif"));
	return GF_OK;
}

static Bool moldmx_process_event(GF_Filter *filter, const GF_FilterEvent *evt)
{
	return GF_FALSE;
}

static void free_text(GF_Filter *filter, GF_FilterPid *pid, GF_FilterPacket *pck)
{
	u32 size;
	free((void *)gf_filter_pck_get_data(pck, &size));
}

static GF_Err moldmx_process(GF_Filter *filter)
{
	GF_MolDmxCtx *ctx = (GF_MolDmxCtx *)gf_filter_get_udta(filter);
	GF_FilterPacket *pck, *dst;
	const u8 *data;
	char *text = NULL;
	size_t len = 0;
	u32 size;
	int res;
	GF_Err e;

	if (ctx->done)
		return GF_EOS;
	pck = gf_filter_pid_get_packet(ctx->ipid);
	if (!pck)
	{
		if (!gf_filter_pid_is_eos(ctx->ipid))
			return GF_OK;
		gf_filter_pid_set_eos(ctx->opid);
		return GF_EOS;
	}
	data = gf_filter_pck_get_data(pck, &size);
	if (!data)
	{
		gf_filter_pid_drop_packet(ctx->ipid);
		return GF_IO_ERR;
	}
	ctx->done = GF_TRUE;
	res = mol_to_cif((const char *)data, size, &text, &len);
	gf_filter_pid_drop_packet(ctx->ipid);
	if ((res == MOL_OK) && (len < 0x7FFFFFFF))
	{
		dst = gf_filter_pck_new_shared(ctx->opid, (u8 *)text, (u32)len, free_text);
		if (dst)
		{
			gf_filter_pck_set_framing(dst, GF_TRUE, GF_TRUE);
			gf_filter_pck_set_sap(dst, GF_FILTER_SAP_1);
			e = gf_filter_pck_send(dst);
		}
		else
		{
			free(text);
			e = GF_OUT_OF_MEM;
		}
		gf_filter_pid_set_eos(ctx->opid);
		return e ? e : GF_EOS;
	}
	free(text);
	GF_LOG(GF_LOG_ERROR, GF_LOG_CONTAINER, ("[MolDmx] %s\n", res == MOL_ERR_MEMORY ? "Not enough memory" : res == MOL_ERR_EMPTY ? "No atoms in this file" : "Truncated or malformed file"));
	gf_filter_pid_set_eos(ctx->opid);
	return res == MOL_ERR_MEMORY ? GF_OUT_OF_MEM : GF_NON_COMPLIANT_BITSTREAM;
}

/* No MIME type here: a filter that has some is only given the files that come with
 * one of them, and web servers have types of their own for these. */
static const GF_FilterCapability MolDmxCaps[] =
	{
		CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_FILE_EXT, "pdb|ent|mol|sdf|sd|mol2|xyz"),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
};

GF_FilterRegister MolDmxRegister = {
	.name = "moldmx",
	GF_FS_SET_DESCRIPTION("Molecule reader")
		GF_FS_SET_HELP("This filter reads the molecules and proteins of PDB, MOL, SDF, MOL2 and XYZ files and passes them on to meshcif as mmCIF, for mesh3d to draw them as a picture or as an interactive scene.")
			.private_size = sizeof(GF_MolDmxCtx),
	.flags = GF_FS_REG_HIDE_WEIGHT,
	SETCAPS(MolDmxCaps),
	.configure_pid = moldmx_configure_pid,
	.process = moldmx_process,
	.process_event = moldmx_process_event,
};

const GF_FilterRegister *EMSCRIPTEN_KEEPALIVE moldmx_register(GF_FilterSession *session)
{
	return &MolDmxRegister;
}

#include "filter_register.h"
__attribute__((constructor))
void register_moldmx(void)
{
	gf_filter_auto_register("moldmx", moldmx_register);
}
