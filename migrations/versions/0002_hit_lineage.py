"""Link inferred breakpoint alignments to immutable original tool hits."""

import sqlalchemy as sa
from alembic import op

revision = "0002"
down_revision = "0001"
branch_labels = None
depends_on = None


def upgrade():
    with op.batch_alter_table("hits") as batch:
        batch.add_column(sa.Column("parent_hit_id", sa.Integer(), nullable=True))
        batch.create_foreign_key("fk_hits_parent_hit_id", "hits", ["parent_hit_id"], ["id"])


def downgrade():
    with op.batch_alter_table("hits") as batch:
        batch.drop_constraint("fk_hits_parent_hit_id", type_="foreignkey")
        batch.drop_column("parent_hit_id")
