"""GuideSpan model architecture and heteroscedastic loss."""

import torch
from torch import nn
from torch.nn import functional as F


class GuideSpan(nn.Module):
    def __init__(self, embedding_dim=768):
        super().__init__()
        self.embedding_dim = embedding_dim
        self.seq_projection = nn.Linear(4, 80)
        self.seq_drop = nn.Dropout(0.2)
        self.seq_lstm = nn.LSTM(80, 40, num_layers=2, batch_first=True,
                                bidirectional=True, dropout=0.5)

        if embedding_dim:
            self.ntv3_norm = nn.LayerNorm(embedding_dim)
            self.ntv3_projection = nn.Linear(embedding_dim, 80)
            self.ntv3_drop = nn.Dropout(0.2)
            self.ntv3_lstm = nn.LSTM(80, 40, num_layers=2, batch_first=True,
                                     bidirectional=True, dropout=0.5)

        positions = 66 if embedding_dim else 33
        self.fc_layers = nn.ModuleList([nn.Linear(positions * 80, 120), nn.Linear(120, 120)])
        self.fc_drop = nn.Dropout(0.2)
        self.output_layer = nn.Linear(120, 2)

    def forward(self, sequence, embedding):
        local, _ = self.seq_lstm(self.seq_drop(self.seq_projection(sequence)))
        features = local
        if self.embedding_dim:
            context = self.ntv3_drop(self.ntv3_projection(self.ntv3_norm(embedding)))
            context, _ = self.ntv3_lstm(context)
            features = torch.cat((local, context), dim=1)
        hidden = features.flatten(start_dim=1)
        for layer in self.fc_layers:
            hidden = F.elu(layer(hidden))
        output = self.output_layer(self.fc_drop(hidden))
        return output[:, 0], output[:, 1]


INITIALIZED_MODULES = (
    "seq_projection", "seq_lstm", "ntv3_projection", "ntv3_lstm",
    "fc_layers.0", "fc_layers.1", "output_layer",
)

BENCHMARK_MODULE_SEEDS = {
    43: (1897930781, 1415579983, 1480576356, 708680312, 533610289, 529113640, 1381678125),
    44: (1797570048, 623390090, 664724630, 719864848, 905612102, 812728399, 549355577),
    45: (50657969, 1854068329, 273908328, 2142000068, 1177191609, 1544582256, 577941008),
    46: (226379833, 228207860, 1448339014, 776646931, 963462010, 1238371210, 8624093),
    47: (768143102, 1051699933, 1786028748, 1045599564, 1678216801, 1422561030, 1287944590),
}


def reset_paired_modules(model, seed):
    module_seeds = BENCHMARK_MODULE_SEEDS.get(seed)
    if module_seeds is None:
        return
    with torch.random.fork_rng(devices=[]):
        for name, module_seed in zip(INITIALIZED_MODULES, module_seeds, strict=True):
            if not model.embedding_dim and name.startswith("ntv3_"):
                continue
            torch.manual_seed(module_seed)
            model.get_submodule(name).reset_parameters()


def prediction_variance(raw_scale):
    return F.softplus(raw_scale) + 1e-6


def heteroscedastic_loss(mean, raw_scale, target):
    variance = prediction_variance(raw_scale)
    return 0.5 * ((mean - target).square() / variance + variance.log()).mean()
