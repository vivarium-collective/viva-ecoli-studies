"""The structural-models plugin — wires its router, static assets, and panel into the workbench."""
from vivarium_workbench.plugins import WorkbenchPlugin

from viva_structural_models.api import router


class StructuralModelsPlugin(WorkbenchPlugin):
    name = "structural-models"

    def register(self, reg):
        reg.api_router(router)        # routes → /api/plugins/structural-models/*
        reg.static_dir("static")      # assets → /plugins/structural-models/*
        reg.ui("static/plugin.json")  # panels + assets to load (below)
