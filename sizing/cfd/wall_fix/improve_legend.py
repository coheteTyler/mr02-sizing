from pathlib import Path
p=Path("/workspace/mr02/work/sizing/cfd/wall_fix_report.py")
s=p.read_text()
a='ax.legend(loc="upper left",fontsize=6.5,framealpha=.92)'
assert a in s
s=s.replace(a,"pass")
b="    fig.colorbar(sc,ax=axs[0,1],fraction=.046,pad=.03,label=\"Time-averaged diesel volume fraction\")"
assert b in s
s=s.replace(b,b+"""
    handles, labels = axs[0,1].get_legend_handles_labels()
    labels = ["Outermost late snapshot" if x.startswith("Outermost late snapshot") else x for x in labels]
    fig.legend(handles, labels, loc="lower center", ncol=6, fontsize=9, frameon=False)""")
s=s.replace("fig.tight_layout(rect=(0,0,1,.96))","fig.tight_layout(rect=(0,.035,1,.96))")
p.write_text(s)
