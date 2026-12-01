"""Export the six appendix figures and a compact numerical audit from run.py output."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

COLORS = {'active p':'#E41A1C', 'active e':'#377EB8', 'random p':'#555555',
          'random e':'#FF7F00', 'known':'#33A02C', 'parametric':'#377EB8',
          'histogram':'#984EA3', 'oracle':'#33A02C', 'fit250':'#377EB8',
          'fit1000':'#984EA3', 'random':'#555555', 'full':'#000000'}
QUALITY = {-1:'Misleading proxy', 0:'No marginal signal', 1:'Informative proxy'}


def style():
    plt.rcParams.update({'font.family':'sans-serif', 'font.sans-serif':['Arial','DejaVu Sans'],
        'font.size':9, 'axes.labelsize':9, 'axes.titlesize':9, 'xtick.labelsize':8,
        'ytick.labelsize':8, 'legend.fontsize':8.5, 'pdf.fonttype':42, 'ps.fonttype':42,
        'axes.linewidth':.6, 'savefig.dpi':180, 'axes.facecolor':'white',
        'figure.facecolor':'white'})


def axes_grid(rows=2, cols=3):
    fig, ax = plt.subplots(rows, cols, figsize=(9.2, 4.9), squeeze=False)
    return fig, ax


def curve(ax, data, metric, label, color, *, x='total_true_query_rate_mean', ls='-', marker='o'):
    if data.empty:
        raise ValueError(f'No data for {label}: {metric}')
    data = data.sort_values(x)
    ax.errorbar(data[x], data[metric+'_mean'], yerr=1.96*data[metric+'_se'].fillna(0),
                color=color, label=label, ls=ls, marker=marker, ms=3, lw=1.15,
                capsize=1.8, elinewidth=.6)


def finish(fig, axes, titles, output, name, *, fdr_ylim=None):
    handles, labels = [], []
    for i, ax in enumerate(axes.flat):
        hh,ll=ax.get_legend_handles_labels()
        for h,l in zip(hh,ll):
            if l not in labels:handles.append(h);labels.append(l)
        ax.add_patch(Rectangle((0,1.02),1,.17,transform=ax.transAxes,
                              facecolor='#D9D9D9',edgecolor='#333333',lw=.6,clip_on=False))
        ax.text(.5,1.105,f'({chr(97+i)}) {titles[i]}',transform=ax.transAxes,
                ha='center',va='center',fontsize=8.5)
        ax.grid(color='#DDDDDD',lw=.5);ax.set_axisbelow(True)
        ax.tick_params(width=.6,length=3)
        if ax.get_ylabel() in ('FDR','Null rejection rate'):
            if fdr_ylim is None:
                ax.axhline(.05,color='black',ls=':',lw=.85)
                ax.set_ylim(bottom=0)
            else:
                ax.set_ylim(*fdr_ylim)
                ax.set_yticks(np.linspace(*fdr_ylim, 4))
                ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter('%.4f'))
        else:ax.set_ylim(0,1)
    fig.legend(handles,labels,loc='center left',bbox_to_anchor=(.79,.5),frameon=False,
               handlelength=2,labelspacing=.85)
    fig.subplots_adjust(left=.075,right=.775,bottom=.115,top=.91,wspace=.48,hspace=.63)
    output.mkdir(parents=True,exist_ok=True)
    fig.savefig(output/(name+'.pdf'),bbox_inches='tight',pad_inches=.04)
    fig.savefig(output/(name+'.png'),bbox_inches='tight',pad_inches=.04)
    plt.close(fig)


def power(s,out,by=False):
    d=s[(s.study=='power')&(s.pi==.2)&(s.rho==.5)]
    fig,axes=axes_grid()
    for col,q in enumerate((-1,0,1)):
        part=d[d.quality==q]
        for row,metric in enumerate(('power','fdp')):
            ax=axes[row,col]
            if by:
                curves=[(part[part.method.str.match(r'active_p_g[0-9.]+_BY$')], 'Active BY','active p','-'),
                        (part[part.method.str.startswith('active_e_at_p_')],'Active e-BH','active e','-'),
                        (part[(part.method=='random_BY')&part.matched_to.str.endswith('_BY')],'Random BY','random p','--'),
                        (part[(part.method=='random_e')&part.matched_to.str.startswith('active_e_at_p_')],'Random e-BH','random e','--')]
            else:
                curves=[(part[part.method.str.match(r'active_p_g[0-9.]+$')],'Active BH','active p','-'),
                        (part[(part.method=='random_BH')&part.matched_to.str.match(r'active_p_g[0-9.]+$')],'Random BH','random p','--'),
                        (part[part.method.str.match(r'active_e_g[0-9.]+$')],'Active e-BH','active e','-'),
                        (part[(part.method=='random_e')&part.matched_to.str.match(r'active_e_g[0-9.]+$')],'Random e-BH','random e','--')]
            for data,label,color,ls in curves:curve(ax,data,metric,label,COLORS[color],ls=ls)
            if metric=='power':
                for method,label,color in ([('full_BY','Full BY','active p'),('full_e','Full e-BH','active e')]
                                           if by else [('full_BH','Full BH','active p'),('full_e','Full e-BH','active e')]):
                    ax.axhline(part[part.method==method].power_mean.iloc[0],color=COLORS[color],ls=':',lw=.9,label=label)
            ax.set_xlabel('True queries / $K$');ax.set_ylabel('Power' if metric=='power' else 'FDR')
            ax.set_xlim(0,1)
    finish(fig,axes,[QUALITY[q] for _ in range(2) for q in (-1,0,1)],out,
           'additional_by_ebh' if by else 'additional_power')


def tuning(s,out):
    d=s[(s.study=='tuning')&(s.pi==.2)]
    fig,axes=axes_grid()
    for col,q in enumerate((-1,0,1)):
        part=d[d.quality==q]
        active=part[part.method.str.startswith('loo_budget_B')]
        random=part[(part.method=='random_e')&part.matched_to.str.startswith('loo_budget_B')]
        for row,metric in enumerate(('power','fdp')):
            ax=axes[row,col]
            curve(ax,active,metric,'Leave one out active e-BH',COLORS['active e'])
            curve(ax,random,metric,'Random e-BH',COLORS['random e'],ls='--')
            full=part[part.method=='full_e'].iloc[0]
            if metric=='power':ax.axhline(full.power_mean,color='black',ls=':',lw=.9,label='Full e-BH')
            ax.set_xlabel('True queries / $K$');ax.set_ylabel('Power' if metric=='power' else 'FDR')
            ax.set_xlim(0,1)
    finish(fig,axes,[QUALITY[q] for _ in range(2) for q in (-1,0,1)],out,'additional_tuning',fdr_ylim=(0,.0012))
    pilot_table(d,out)


def pilot_table(data,out):
    """Small paired-pilot comparison; values in parentheses are Monte Carlo SEs."""
    lines=[r'\begin{tabular}{lrrr}',r'\hline',
           r'Rule & Power (MC SE) & FDR (MC SE) & Queries / $K$ (MC SE)\\',r'\hline']
    methods=[('fixed',r'Fixed $\gamma=0.5$'),('pilot_growth_200','Pilot 200'),
             ('pilot_growth_1000','Pilot 1000'),('population_growth_oracle','Growth reference')]
    for q in (-1,0,1):
        lines.append(r'\multicolumn{4}{l}{'+QUALITY[q]+r'}\\')
        for method,label in methods:
            row=data[(data.quality==q)&(data.method==method)]
            if len(row)!=1:raise ValueError(f'Expected one row: {q}, {method}')
            v=row.iloc[0]
            power=f'{v.power_mean:.3f} ({v.power_se:.3f})'
            fdr=f'{v.fdp_mean:.5f} ({v.fdp_se:.5f})'
            cost=f'{v.total_true_query_rate_mean:.3f} ({v.total_true_query_rate_se:.3f})'
            lines.append(f'{label} & {power} & {fdr} & {cost}'+r'\\')
        lines.append(r'\hline')
    lines.append(r'\end{tabular}')
    (out/'pilot_tuning_table.tex').write_text('\n'.join(lines)+'\n')


def density(s,out):
    d=s[(s.study=='density')&(s.pi==.2)]
    fig,axes=axes_grid(2,2)
    titles=[]
    for row,metric in enumerate(('fdp','power')):
        for col,rho in enumerate((0.,.5)):
            ax=axes[row,col];part=d[d.rho==rho]
            for method,label in [('known','Known density'),('parametric','Beta density fit'),('histogram','Histogram fit')]:
                for n,ls,mk in [(250,'-','o'),(1000,'--','s')]:
                    curve(ax,part[(part.calibration_n==n)&(part.method==f'density_{method}_eta1')],
                          metric,label if method=='known' else f'{label}, {n}',COLORS[method],
                          x='contamination',ls=ls,marker=mk) if method!='known' or n==250 else None
            ax.set_xlabel('Calibration contamination');ax.set_ylabel('FDR' if metric=='fdp' else 'Power')
            titles.append('Independent' if rho==0 else 'Correlation = 0.5')
    finish(fig,axes,titles,out,'additional_density')


def joint(s,out):
    d=s[(s.study=='joint')&(s.pi==.2)]
    fig,axes=axes_grid()
    cases=[(0.,.5,'Clean calibration'),(.2,.5,'20% contamination'),(0.,.2,'Null distribution shift')]
    for col,(contam,shape,title) in enumerate(cases):
        part=d[(d.contamination==contam)&(d.eval_null_shape==shape)]
        for row,metric in enumerate(('fdp','power')):
            ax=axes[row,col]
            for n in (250,1000):
                curve(ax,part[(part.calibration_n==n)&part.method.str.startswith('joint_estimated_')],metric,
                      f'Fitted law, {n}',COLORS[f'fit{n}'])
            ref=part[part.calibration_n==1000]
            curve(ax,ref[ref.method.str.startswith('joint_oracle_')],metric,'Known law, cost 1000',COLORS['oracle'],ls=':')
            random = part[(part.method=='random_BH')&part.matched_to.str.startswith('joint_estimated_')]
            # Include both minimum calibration budgets without duplicate matched
            # total budgets from the two independent calibration configurations.
            random = random[(random.calibration_n==250)|random.matched_to.eq('joint_estimated_B0.2')]
            curve(ax,random,metric,'Random BH, total cost',COLORS['random'],ls='--')
            ax.set_xlabel('Total true queries / $K$');ax.set_ylabel('FDR' if metric=='fdp' else 'Power')
    finish(fig,axes,[x[2] for _ in range(2) for x in cases],out,'additional_joint')


def proximal(s,out):
    # Only marginal rejection at .05 under the global null is displayed.
    d=s[(s.study=='proximal') & (s.pi==0.)]
    fig,axes=axes_grid(1,1)
    fig.set_size_inches(7.4,3.7)
    ax=axes[0,0]
    specs=[('full_BH','Proximal p-value','#33A02C'),
           ('active_p_g0.9','Basic active, gamma = 0.9','#E41A1C'),
           ('density_histogram_same_data','Density active, histogram','#377EB8')]
    for method,label,color in specs:
        curve(ax,d[d.method==method],'null_rejection_005',label,color,x='confounding')
    ax.set_xlabel('Confounding strength')
    ax.set_ylabel('Null rejection rate')
    ax.set_xticks([0,.75,1.5])
    finish(fig,axes,['Marginal rejection at threshold 0.05'],out,'additional_proximal')


def audit(s,out):
    rows=[]
    for study,selector in [
        ('power',(s.study=='power')&(s.pi==.2)&(s.rho==.5)),
        ('tuning',(s.study=='tuning')&(s.pi==.2)),
        ('density',(s.study=='density')&(s.pi==.2)),
        ('joint',(s.study=='joint')&(s.pi==.2)),
        ('proximal',s.study=='proximal')]:
        part=s[selector].copy()
        cols=[c for c in ['study','pi','quality','rho','calibration_n','contamination','eval_null_shape','confounding',
                         'method','matched_to','replicates','fdp_mean','fdp_se','power_mean','power_se',
                         'total_true_query_rate_mean','proximal_null_rejection_005_mean'] if c in part]
        if study == 'proximal':
            part=part[(part.pi==0.) & part.method.isin(
                ['full_BH','active_p_g0.9','density_histogram_same_data'])]
            cols=[c for c in ['study','pi','confounding','method','replicates',
                             'null_rejection_005_mean','null_rejection_005_se'] if c in part]
        part[cols].to_csv(out/f'{study}_figure_data.csv',index=False)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--results',type=Path,default=Path(__file__).parent/'results'/'appendix_v2')
    parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[3]/'active_mt'/'figures'/'additional_simulations')
    parser.add_argument('--figures', nargs='+', choices=['power','by_ebh','tuning','density','joint','proximal'],
                        default=['power','by_ebh','tuning','density','joint','proximal'])
    args=parser.parse_args();style()
    s=pd.read_csv(args.results/'summary.csv').fillna({'matched_to':''})
    if set(s.design)!={'appendix_v2'}:raise ValueError('Unexpected simulation design')
    jobs = {'power':lambda:power(s,args.output), 'by_ebh':lambda:power(s,args.output,True),
            'tuning':lambda:tuning(s,args.output), 'density':lambda:density(s,args.output),
            'joint':lambda:joint(s,args.output), 'proximal':lambda:proximal(s,args.output)}
    for name in args.figures:
        jobs[name]()
    audit(s,args.output)
    print(f'Saved {len(args.figures)} vector figures and numerical data to {args.output}')

if __name__=='__main__':main()
