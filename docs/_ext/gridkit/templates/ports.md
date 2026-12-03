Name | Port | Description
-----|------|------------
{% for port, entries in [("Bus", component.buses), ("Input", component.inputs), ("Output", component.outputs)] %}
{% for entry in entries %}
`{{ entry.name }}` | {{ port }} | {{ entry.description }}
{% endfor %}
{% endfor %}
