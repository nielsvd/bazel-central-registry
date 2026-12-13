"""Starlark rule for generating hpipm_target.h without deprecated skylib constraints."""

def _hpipm_target_header_impl(ctx):
    macro = "TARGET_" + ctx.attr.effective_target
    out = ctx.outputs.out
    ctx.actions.write(
        output = out,
        content = "#ifndef {0}\n#define {0}\n#endif\n".format(macro),
    )
    return [DefaultInfo(files = depset([out]))]

hpipm_target_header = rule(
    implementation = _hpipm_target_header_impl,
    attrs = {
        "out": attr.output(mandatory = True),
        "effective_target": attr.string(mandatory = True),
    },
)
