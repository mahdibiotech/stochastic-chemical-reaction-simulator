import matplotlib.pyplot as plt


def plot_trajectory(result, title="Stochastic chemical reaction simulation", save_path=None):
    fig, ax = plt.subplots(figsize=(10, 6))
    for species, values in result.populations.items():
        ax.step(result.time, values, where="post", label=species, linewidth=1.8)
    ax.set_xlabel("Time")
    ax.set_ylabel("Number of molecules")
    ax.set_title(title)
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=180, bbox_inches="tight")
    return fig, ax


def plot_means(time, means, title="Mean population over simulations", save_path=None):
    fig, ax = plt.subplots(figsize=(10, 6))
    for species, values in means.items():
        ax.plot(time, values, label=species, linewidth=2)
    ax.set_xlabel("Time")
    ax.set_ylabel("Mean number of molecules")
    ax.set_title(title)
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=180, bbox_inches="tight")
    return fig, ax
